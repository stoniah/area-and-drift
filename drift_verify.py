"""Fixed point verification. Only the Python standard library is needed.
All bounds and comparisons use integers. See drift-checks.md for the proof.
"""
import gzip
from math import isqrt
import sys
from pathlib import Path

Q=10**56
S=10**20
assert Q%S==0


def roots(n):
    assert 4<=n<=2**22 and n&(n-1)==0
    # cos(pi/2)=0. Repeated positive half-angle cosine rounded down.
    c=0
    for _ in range(n.bit_length()-3):
        c=isqrt(Q*(Q+c)//2)
    s=-isqrt(Q*Q-c*c)
    # Norm of (c+i*s)/Q <= 1. Negative Fourier sign.
    assert c*c+s*s<=Q*Q
    t=[(Q,0)]
    a,b=Q,0
    for _ in range(n-1):
        a,b=(a*c-b*s)//Q,(a*s+b*c)//Q
        t.append((a,b))
    return t,n*(4*isqrt(Q)+2)


def fft(x,t,et):
    n=len(x)
    assert len(t)==n and sum(abs(a)+abs(b) for a,b in x)<=Q
    # Decimation in time with bit reversal.
    j=0
    x=x.copy()
    for i in range(1,n):
        bit=n>>1
        while j&bit:
            j^=bit
            bit>>=1
        j|=bit
        if i<j:x[i],x[j]=x[j],x[i]
    width,err=2,0
    while width<=n:
        half=width//2
        jump=n//width
        assert err<=Q
        for base in range(0,n,width):
            for k in range(half):
                a,b=x[base+k]
                c,d=x[base+k+half]
                u,v=t[k*jump]
                g=(u*c-v*d)//Q
                h=(u*d+v*c)//Q
                x[base+k]=(a+g,b+h)
                x[base+k+half]=(a-g,b-h)
        err=2*err+2*et+2
        width*=2
    return x,err


def ceilnorm(a,b):
    return isqrt(a*a+b*b)+1


def verify(filename):
    with gzip.open(filename,"rt",encoding="ascii") as f:
        n=int(next(f))
        assert n==131072
        x=[(0,0)]
        dual=[(0,0)]
        for row in f:
            p,a,b=map(int,row.split())
            assert p>=0
            x.append((p*(Q//S),0))
            dual.append((a*(Q//S),-b*(Q//S))) # conjugate for adjoint
    assert len(x)==len(dual)==n
    x[0]=(Q-sum(a for a,_ in x),0)
    assert x[0][0]>=0
    t,et=roots(n)
    z,ez=fft(x,t,et)
    M=max(Q,max(ceilnorm(Q-a,b) for a,b in z)+ez)
    score=-z[1][1]-ez
    assert score>0
    y,ey=fft(dual,t,et)
    v0=sum(a for a,b in dual)
    assert v0>=0  # extra condition used by the direct Lean implication
    slack=max(0,max(-t[j][1]-v0+y[j][0] for j in range(n))+ey+et)
    bound=slack+sum(ceilnorm(a,b) for a,b in dual)
    # Continuous upper uses piecewise linear interpolation error <= 5/n^2.
    scale=10**13
    lo=scale*score//M
    hi=(scale*bound+Q-1)//Q
    global_hi=(scale*(bound*n*n+5*Q)+Q*n*n-1)//(Q*n*n)
    print("grid",n,"units 1/"+str(scale))
    print("FFT error at most",ez,"/"+str(Q))
    print("finite bounds",lo,hi)
    print("universal bounds",lo,global_hi)
    assert lo>6335452518000 and global_hi<6335452524000
    print("nearest value to nine places 0.633545252")


if __name__=="__main__":
    if not __debug__:raise SystemExit("use Python assertions")
    verify(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("drift-witness.txt.gz"))
