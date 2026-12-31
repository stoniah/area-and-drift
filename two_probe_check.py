"""Independent finite-sample and limiting-law checks. Diagnostics only."""
from math import comb, factorial
import numpy as np


def probe(rng, k, r, n, t):
    V = rng.normal(size=(n,k,2))
    A = rng.normal(size=(n,k+r,k))
    B = k * (A.transpose(0,2,1) @ A)
    return V.transpose(0,2,1) @ np.linalg.solve(B + t*np.eye(k), V)


def statistics(R):
    tr = R.trace(axis1=1,axis2=2)
    D = np.array([.65,.3])
    eig = np.linalg.eigvalsh(R * np.sqrt(D[:,None]*D[None,:]))[:,1]
    return np.stack((np.ones(len(R)),np.exp(-tr),eig>1), axis=1)


def weight(R,k,r,t):
    tr = R.trace(axis1=1,axis2=2)
    det = np.linalg.det(R)
    w = np.zeros(len(R))
    for j in range((k+1) if k else 48):
        h = factorial(r)*t**j/factorial(j+r)
        if k:
            w += h*(comb(k,j) + (k*comb(k-1,j-1)*tr if j else 0)
                    + (k*k*comb(k-2,j-2)*det if j>1 else 0))/k**j
        else:
            w += h*(1+j*tr+j*(j-1)*det)/factorial(j)
    return w*np.exp(-t*tr/2)


def main():
    rng = np.random.default_rng(625310)
    n = 40000
    for k,r,t in ((2,0,.4),(5,1,1.),(8,3,2.),(7,0,1.7)):
        direct = statistics(probe(rng,k,r,n,t))
        base = probe(rng,k,r,n,0)
        tilted = statistics(base)*weight(base,k,r,t)[:,None]
        delta = tilted-direct
        se = delta.std(axis=0,ddof=1)/np.sqrt(n)
        assert np.all(abs(delta.mean(axis=0)) < 6*se)
        print(k,r,t,"finite residuals",delta.mean(axis=0).round(6),"SE",se.round(6))
    for r in (0,1,3):
        H = rng.normal(size=(n,r+2,2))
        R = np.linalg.inv(H.transpose(0,2,1) @ H)
        for t in (.4,1.7,4.):
            w = weight(R,None,r,t)
            se = w.std(ddof=1)/np.sqrt(n)
            print("limiting mass",r,t,round(w.mean(),6),"SE",round(se,6))
            assert abs(w.mean()-1) < 6*se


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
