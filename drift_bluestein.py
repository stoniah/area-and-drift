"""Independent check of both witnesses. Python standard library only.
Positive Fourier sign, Taylor/Machin enclosures, periodic chirp transform
and convolution by exact decimal polynomial packing. No shared FFT code.
"""
from decimal import Decimal,localcontext,Inexact,Rounded
from fractions import Fraction
from math import isqrt, factorial
from pathlib import Path
from functools import lru_cache
import gzip

HERE=Path(__file__).parent
Q=10**20
F=10**48
K=40


def pi_bounds():
    def atan(x):
        terms=[Fraction((-1)**k,x**(2*k+1)*(2*k+1)) for k in range(41)]
        return sum(terms[:-1]),sum(terms)
    a,b=atan(5)
    c,d=atan(239)
    l,u=16*a-4*d,16*b-4*c
    assert 3<l<u<Fraction(22,7) and u-l<Fraction(1,F)
    return int(l*F)


PI=pi_bounds()
# Unit circle point errors <4/Q in modulus. Check scalar error budget.
assert (Fraction(3,F)+Fraction(2**(K+2),F)+Fraction(2**(K+1),factorial(K+1)))<Fraction(1,Q)
assert Q>100


@lru_cache(maxsize=131072)
def cis(idx,n):
    # Angle pi*idx/n, reduce to first quadrant then rotate by i^s.
    s,t=divmod(idx%(2*n),n//2)
    x=t*PI//n
    assert 0<=x<2*F
    z,a,b=F,F,0
    for j in range(1,K+1):
        z=z*x//(j*F)
        if j%4==0:a+=z
        elif j%4==1:b+=z
        elif j%4==2:a-=z
        else:b-=z
    a,b=a*Q//F,b*Q//F
    for _ in range(s):a,b=-b,a
    return a,b


def circular(x,y):
    # base 10^72, nonnegative shifted coefficients, no carry.
    n=len(x)
    w=72
    assert len(y)==n
    a=max(map(abs,x))
    b=max(map(abs,y))
    if a*b==0:return [0]*n
    assert 4*a*b*n<10**w
    def pack(v,offset):
        return Decimal("".join(str(c+offset).zfill(w) for c in reversed(v)))
    with localcontext() as ctx:
        ctx.prec=2*n*w+1
        ctx.Emax=ctx.prec+10
        ctx.traps[Inexact]=True
        ctx.traps[Rounded]=True
        prod=pack(x,a)*pack(y,b)
        assert prod.as_tuple().exponent==0 if n<1024 else prod.same_quantum(Decimal(1))
        digits=format(prod,"f").zfill(2*n*w)
    assert len(digits)==2*n*w
    offset=a*sum(y)+b*sum(x)+n*a*b
    return [int(digits[(2*n-1-i)*w:(2*n-i)*w])+
            int(digits[(n-1-i)*w:(n-i)*w])-offset for i in range(n)]


def transform(data):
    n=len(data)
    assert n%2==0 and n<=131072
    assert sum(abs(a)+abs(b) for a,b in data)<=Q
    chirp=[cis(j*j%(2*n),n) for j in range(n)]
    x1=[a*u-b*v for (a,b),(u,v) in zip(data,chirp)]
    x2=[b*u+a*v for (a,b),(u,v) in zip(data,chirp)]
    y1=[x[0] for x in chirp]
    y2=[-x[1] for x in chirp]
    r=circular(x1,y1)
    s=circular(x2,y2)
    t=circular([a+b for a,b in zip(x1,x2)],[a+b for a,b in zip(y1,y2)])
    return [((a-b)*u-(c-a-b)*v,(c-a-b)*u+(a-b)*v)
            for a,b,c,(u,v) in zip(r,s,t,chirp)]


def check():
    # DFT outputs have denominator D and complex absolute error <= E/D.
    D=Q**4
    E=16*Q**3
    assert (Q+4)**3-Q**3<=16*Q**2
    with gzip.open(HERE/"drift-witness.txt.gz","rt") as fh:
        n=int(next(fh))
        p=[(0,0)]
        v=[(0,0)]
        for row in fh:
            a,b,c=map(int,row.split())
            assert a>=0
            p.append((a,0))
            v.append((b,c))
    assert n==len(p)==len(v)==131072
    z=transform(p)
    # No reconstruction of p0 needed. Compute with off-origin weights only.
    mass=sum(a for a,b in p)*Q**3
    radius=max([D]+[1+isqrt((mass-x)**2+y*y)+E for x,y in z])
    assert (z[1][1]-E)*10**13 >= 6335452519558*radius
    print("main primal checked",flush=True)
    M=sum(b for b,c in v)*Q**3
    assert M>=0
    vlen=sum(isqrt((b*b+c*c)*Q**6)+1 for b,c in v)
    u=0
    for j,(x,y) in enumerate(transform(v)):
        sine=cis(2*j,n)[1]*Q**3
        u=max(u,sine+x-M+E+4*Q**3)
    assert (u+vlen)*10**13<=6335452519590*D
    assert ((u+vlen)*n*n+5*D)*10**13<=6335452522501*D*n*n
    print("main dual checked, universal [0.6335452519558, 0.6335452522501]",flush=True)
    w=[(0,0)]+[(int(a)*10**8,0) for a in (HERE/"drift-relax.txt").read_text().split()]
    assert len(w)==128 and min(a for a,_ in w)>=0
    z=transform(w)
    mass=sum(a for a,_ in w)*Q**3
    for j in range(2,127):
        x,y=z[j]
        assert (mass-x)**2+y*y<=(D-E)**2
    coeff=lambda i:i*(65-i) if 1<=i<=64 else 0
    C=[sum(coeff(i)*coeff(i+k) for i in range(1,65)) for k in range(65)]
    assert C==sorted(C,reverse=True) and C[64]==0
    assert (z[1][1]-E)*C[1]*10**5>63567*C[0]*D
    print("relaxed witness checked, smoothed sine > 0.63567")


if __name__=="__main__":
    if not __debug__:raise SystemExit("use Python assertions")
    check()
