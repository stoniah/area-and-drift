"""Spectral-mode check on a smoothed finite-grid proxy in drift-modes.md.
This is a numerical diagnostic. It does not certify continuum lifts.
"""
import gzip
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve


def law():
    with gzip.open(Path(__file__).with_name("drift-witness.txt.gz"), "rt") as fp:
        n = int(next(fp))
        raw = [int(s.split()[0]) for s in fp]
    # The origin weight is half of a right-limit trapezoidal weight.
    f = np.array([2*(10**20-sum(raw))]+raw, dtype=float)*n/1e20
    last = np.flatnonzero(f)[-1]
    assert np.min(f[:last+1]) > 0
    return np.arange(last+2)*2*np.pi/n, f[:last+2]


def proxy(m):
    t, b = law()
    u = np.linspace(0,t[-1],m+1)
    f = np.interp(u,t,b)
    step = u[1]
    w = np.full(m+1,step/(2*np.pi))
    w[[0,m]] *= .5
    f /= w @ f
    p = f.copy()
    K = np.zeros((m+1,m+1))
    for j in range(m):
        k = m+1-j
        wt = w[:k].copy()
        wt[-1] = w[-1]
        p[j] -= (wt*f[:k]) @ f[j:]
        K[j,j:] += wt*f[:k]
        K[j,:k] -= wt*f[j:]

    def mode(a,b):
        def P(v):
            return 2*np.dot(p*w, np.cos(v*u))
        root = brentq(P,a,b)
        q = np.zeros(m+1)
        for j in range(m):
            q[j] = step*np.trapezoid(p[j:]*np.cos(root*u[:m+1-j]))
        assert abs(q[0]) < 1e-10
        q[0] = 0
        return root,q

    z,q = mode(3.75,3.91)
    y,r = mode(6.6,7)
    h = solve(np.eye(m+1)-K,q-r)
    assert np.linalg.norm(h-q+r-K @ h) < 1e-10
    assert abs(h[0])+abs(h[-1]) < 1e-10
    h[0] = h[-1] = 0
    ratio = np.max(abs(h[1:-1])/(f[1:-1]*u[1:-1]))
    assert 0 < ratio < 100
    v = np.linspace(.05,32,640)
    A = np.exp(-1j*np.outer(v,u))
    Z = 1-A @ (w*f)
    H = A @ (w*h)
    Q = 2*np.imag(H*Z.conjugate())
    pred = v*(1-abs(Z)**2)*(1/(v**2-z**2)-1/(v**2-y**2))
    good = (abs(v-z)>.2)&(abs(v-y)>.2)
    err = max(abs(Q[good]-pred[good]))
    grid = []
    for sign in (-1,1):
        a = (u*f-sign*h/(4*ratio))/(2*np.pi)
        assert np.min(a) >= 0 and np.min(f-a) >= 0
        U = Z-(np.exp(2j*np.pi*v)-1)*(A @ (w*a))
        grid.append(max(abs(U[np.abs(v-v.round())>.01]))-1)
    print("steps",m,"roots",round(z,7),round(y,7),
          "relative amplitude",round(ratio,6),
          "residual",format(err,".4g"),"sampled excess",format(max(grid),".4g"))
    return err


def spectral():
    # A finite analogue has a constant zero eigenvector. The infinite
    # problem excludes it by divergent total weight.
    n = np.array([3,5,7,22,24,43,45,66,87,108],float)
    mu = 1+.2*np.cos(n)
    d = 1/n**2
    u = np.sqrt(mu)*d
    mat = np.diag(d)-np.outer(u,u)/(mu @ d)
    vals,vec = np.linalg.eigh(mat)
    assert abs(vals[0]) < 1e-13
    for j in range(1,len(n)):
        z = 1/vals[j]
        assert n[-j-1]**2 < z < n[-j]**2
        a = np.sqrt(mu)/(n**2-z)
        assert abs(mu @ (1/(n**2-z))) < 1e-9
        assert abs(abs(a @ vec[:,j])/np.linalg.norm(a)-1) < 1e-10
    print("Finite rank-one model passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    spectral()
    errors = [proxy(m) for m in (256,512,1024)]
    assert errors[-1] < errors[0]/5 and errors[-1] < 2e-5
