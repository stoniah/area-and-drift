"""Separation of bounded optimizers using five disk contacts.
Run after the certificate suite listed in drift-reach.md.
"""
from fractions import Fraction as R
from math import isqrt
from drift_bluestein import PI,F,Q,cis

if not __debug__:
    raise RuntimeError("Enable assertions")

d=100000
orders=(1,2,4,6,8)
sines=(63355,7800,14600,18500,10680)
cosines=tuple(isqrt(d*d-b*b) for b in sines)
weights=(27410,37847,76921,-100000,59085,-32448)
const=-439277
oc=(47256,291351,37518,24255,19130)
os=(684802,90004,-156846,94079,-54423)

def costs():
    # Certified arc and directions from the upstream results.
    for i,(a,b) in enumerate(zip(cosines,sines)):
        db=1 if i==0 else 50
        da=3 if i==0 else 11
        assert (a-da)**2+(b+db)**2<=d*d
        assert (a+da)**2+(b-db)**2>=d*d
        assert da*da+db*db<52**2
    moment=const*d
    for i,(u,v,x,y) in enumerate(zip(oc,os,cosines,sines)):
        moment+=u*(d-x)+v*y-abs(u)*(3 if i==0 else 11)-abs(v)*(1 if i==0 else 50)
    assert 1000*moment>25*d*d
    assert 5*sum(abs(w) for w in weights[2:])*52*1000<8*d*d
    assert sum(map(abs,weights))<4*d
    assert const+sum(oc)<0
    assert weights[0]*d+sum(w*b-abs(w)*50 for w,b in zip(weights[2:],sines[1:]))>0
    assert sum(map(abs,oc+os))+abs(const)<24*d
    return R(moment,d*d)

def check():
    print("Minorant expectation lower bound",float(costs()))
    # Both functions are computed on j*pi/N, using the Machin enclosure.
    N=2048
    lower=1
    for j in range(N+1):
        cs=[cis(j*n,N) for n in orders]
        phi=d*(cs[0][0]*weights[0]+cs[0][1]*weights[1])
        for a,b,w,(c,s) in zip(cosines[1:],sines[1:],weights[2:],cs[1:]):
            phi+=w*(a*s+b*c)
        p=const*Q+sum(x*c+y*s for x,y,(c,s) in zip(oc,os,cs))
        for t in ((j,j-2*N) if 2*j>=N else (j,)):
            gap=R(PI*t*phi-p*d*F*N,d*d*F*N*Q)
            lower=min(lower,gap)
    # Combined coefficient modulus <= 24 + 5*4 and angle error <= 6/F.
    assert 44*R(4,Q)+R(24,F)<R(1,10**12)
    assert lower>-R(1,1000)
    # Uniform second derivative upper bound and linear interpolation error.
    bound=24*8**2 + 5*4*8**2 + 2*8*4
    assert bound*R(22,7)**2/(8*N**2)<R(1,1000)
    print("Centered grid discrepancy above -0.001. Actual discrepancy above -0.011.")
    print("Exact optimal-law lower estimate above 0.014.")

if __name__=="__main__":
    check()
