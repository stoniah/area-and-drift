"""Verify uniform first, second, fourth and sixth disk multipliers.

All comparisons use integers and fractions. The trigonometric enclosure is
the Machin-Taylor checker from drift_bluestein.py. Numerical optimization
only proposes the input file.
"""
from pathlib import Path
from math import isqrt
from fractions import Fraction as F
import sys
from drift_bluestein import Q, cis

S = 10**12
DATA = Path(__file__).with_name("disk-witness.txt")
KNOTS = (800,820,850,925,1000)
LINES = (802,820,875,950)
TARGETS = {1:F(1,1000),2:F(28,100),4:F(3,100),6:F(5,1000)}
N = 16384


def upper(v):
    assert all(1<=k<=100 for k in v)
    total = sum(isqrt(a*a+b*b)+1 for a,b in v.values())
    cost = sum(abs(a)+abs(b) for a,b in v.values())
    curve = S+sum(k*k*(abs(a)+abs(b)) for k,(a,b) in v.items())
    roots = [cis(2*i,N) for i in range(N)]
    largest = 0
    for j in range(N):
        value = S*roots[j][1]
        for k,(a,b) in v.items():
            x,y = roots[(k*j)%N]
            value -= a*(Q-x)+b*y
        largest = max(largest, value)
    intercept = F(total,S)
    slope = F(largest+4*(S+cost),S*Q)+F(5*curve,S*N*N)
    return intercept,slope


def relaxed(w,i,r):
    n = 200 if r==1 else 120
    mass = F(i,1000)
    assert min(w.values())>=0 and all(0<=j<n for j in w)
    assert F(sum(w.values()),S)<=mass
    roots = [cis(2*i,n) for i in range(n)]
    scale = S*Q
    for k in range(1,1+n//2):
        X=Y=0
        for j,m in w.items():
            a,b = roots[(j*k)%n]
            X+=m*(Q-a)
            Y+=m*b
        radius = isqrt(X*X+Y*Y)+1+4*S
        if k==1:
            raw = Y-4*S
            xlower = X-4*S
        if k==r:
            special = radius
        else:
            scale=max(scale,radius)
    score = F(raw,scale)
    bad = F(special,scale)
    assert score>0 and bad>1
    # Residual mass after scaling is <= original. A hat of half-width
    # 2*pi*c/n has multiplier sinc(pi*c*k/n)^2.
    if r==1 and i<=820:
        c,q=F(1,4),F(5,6)
    elif r==1 and i==850:
        c,q=F(1,2),F(42,100)
    else:
        c,q=F(1),F(1,16)
    assert (1-q)*mass+q*bad<=1 or (i==1000 and
            (1-q)*F(sum(w.values())*Q,scale)+q*bad<=1)
    low=score*(1-F(10,3)*c*c/(n*n))
    if r==1 and i==800:
        # Smoothing moves the real part towards the mass, by a convex combination.
        assert min(F(xlower,scale),F(sum(w.values())*Q,scale)) > F(798,1000)
        assert low>F(615,1000)
        assert F(6,5)**2>1+((F(6,5)-F(798,1000))/F(615,1000))**2
    return low,bad-1


def check(path):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    lines={i:{} for i in LINES}
    primal={(r,i):{} for r in TARGETS for i in KNOTS}
    for line in Path(path).read_text().splitlines():
        r,i,j,*w = map(int,line.split())
        if r==0:
            a,b=w
            lines[i][j]=(a,b)
        else:
            primal[r,i][j],=w
    L = {i:upper(v) for i,v in lines.items()}
    for r,floor in TARGETS.items():
        certs={i:relaxed(primal[r,i],i,r) for i in KNOTS}
        for a,b,j in zip(KNOTS,KNOTS[1:],LINES):
            intercept,slope=L[j]
            gaps = []
            for x in (a,b):
                y,bad=certs[x]
                margin=y-intercept-slope*F(x,1000)-floor*bad
                assert margin>0,(r,x,j,margin)
                gaps.append(int(margin*10**9))
            print("mode",r,"endpoints",a,b,"margin * 1e9 floored",*gaps)


if __name__=="__main__":
    check(sys.argv[1] if len(sys.argv)>1 else DATA)
