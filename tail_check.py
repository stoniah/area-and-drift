"""Exact reflected-walk checks and a floating-point diagnostic for the saved grid."""
from fractions import Fraction as F
import gzip
from pathlib import Path
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")


def discrete():
    for n in range(1,20):
        w = [F((-1)**i*(i+3), i+1) for i in range(n+1)]
        p = [(i**2+3*i+1)%7 for i in range(n+1)]
        p = [F(x,sum(p)) for x in p]
        def trap(f,s):
            return sum((f[i]+f[i+1])/2 for i in range(s))
        K = [sum(w[abs(i-j)]*pj for j,pj in enumerate(p)) for i in range(n+1)]
        for t in range(n+1):
            row = [w[abs(i-t)] for i in range(n+1)]
            for s in range(n+1):
                sign = (s>=t)-(s<t)
                assert trap(row,s) == trap(w,t)+sign*trap(w,abs(s-t))
        assert not sum(p[s]*(trap(w,s)-trap(K,s)) for s in range(n+1))
    print("Exact rational reflected walks passed")


def grid():
    path = Path(__file__).with_name("drift-witness.txt.gz")
    with gzip.open(path,"rt") as f:
        n = int(next(f))
        raw = [tuple(map(int,s.split())) for s in f]
    assert len(raw) == n-1
    mass0 = 10**20 - sum(row[0] for row in raw)
    N = max(i for i,row in enumerate(raw,1) if row[0])
    assert mass0>0 and N<n//2 and all(row[0]>0 for row in raw[:N])
    p, v, w = np.array([(mass0,0,0)]+raw,dtype=float).T/1.e20
    z = 1-np.fft.fft(p)
    dual = v+1j*w
    a = abs(dual)
    assert np.allclose(a[1:],a[:0:-1],rtol=0,atol=1.e-16)
    d = 2*np.pi/n
    x = d*np.arange(n)
    # Construct (I-K)W directly from the transition and the cosine series.
    W = n*np.fft.ifft(a).real
    V = W - np.fft.ifft(np.fft.fft(W)*np.fft.fft(p)).real
    R = V[0]-V-np.sin(x)
    u = p @ (1-np.cos(x))
    mean = p @ x
    left = V[0]*mean - (d/2)/np.tan(d/2)*u
    right = (d/2)*p[1:] @ np.cumsum(R[:-1]+R[1:])
    assert abs(left-right)<1.e-12
    print("Grid and last positive index",n,N)
    print("Discovered endpoint divided by pi",2*N/n)
    print("Finite tail residual and discrepancy",f"{left:.4g}",f"{abs(left-right):.4g}")
    print("Total mismatch of vector dual and weighted moments",f"{sum(abs(dual-a*z)):.4g}")
    print("Largest absolute residual over positive nodes",f"{max(abs(R[:N+1])):.4g}")


if __name__ == "__main__":
    discrete()
    grid()
