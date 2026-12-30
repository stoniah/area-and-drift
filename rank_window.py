"""Numerical checks of the rank-window argument. NumPy only."""
from itertools import combinations
import numpy as np


def coords(Y,p):
    n,k=Y.shape
    table={I:np.linalg.det(Y[list(I)]) for I in combinations(range(n),k)}
    den=sum(abs(v)**p for v in table.values())**(1/p)
    return {I:v/den for I,v in table.items()}


def flatten(n,k,table):
    pairs=list(combinations(range(n),k-1))
    X=np.zeros((n,len(pairs)))
    for i in range(n):
        for j,K in enumerate(pairs):
            if i not in K:
                sign=(-1)**sum(x<i for x in K)
                X[i,j]=sign*table[tuple(sorted((i,)+K))]
    return X


def proj(Y,p):
    n,k=Y.shape
    X=flatten(n,k,coords(Y,p))
    return X@(np.sign(X)*abs(X)**(p-1)).T


def power(v,z):
    return np.sign(v)*np.exp(z*np.log(np.maximum(abs(v),1e-300)))


def test(n,k,r,p,rng):
    W=np.linalg.qr(rng.normal(size=(n,r)))[0]
    c=np.sum(W*W,axis=1)
    U=W/np.sqrt(c)[:,None]
    Y=np.linalg.qr(rng.normal(size=(n,n)))[0]
    P=proj(Y[:,:k],p)
    assert np.linalg.norm(P.T+proj(Y[:,k:],p)-np.eye(n))<1e-10
    X=flatten(n,k,coords(Y[:,:k],p))
    a=1/p
    theta=abs(2*a-1)
    b=min(r,k)
    B=k*np.sqrt(r)

    def evaluate(s):
        L=(U*c[:,None]**s)@(U*c[:,None]**(1-s)).T
        C=power(X,p*s)@power(X,p*(1-s)).T
        return np.trace(L@C),L,C

    f,L,C=evaluate(a)
    assert np.linalg.norm(C-P)<1e-10
    assert np.linalg.norm(L@L-L)<1e-10
    assert abs(evaluate(1-a)[0]-f)<1e-10
    assert f<=(1-theta**2)*b+theta**2*B+1e-10
    assert f<=b*np.cosh(theta*np.arcsinh(np.sqrt(B/b)))**2+1e-10
    for v in (0.,.7,-2.5):
        h,A,D=evaluate(.5+v*1j)
        assert abs(h.imag)<1e-10 and -1e-10<=h.real<=b+1e-10
        assert np.linalg.norm(A-A.conj().T)<1e-10
        assert np.linalg.eigvalsh(D).max()<1+1e-10
        assert abs(evaluate(1.+v*1j)[0])<=B+1e-10


if __name__=="__main__":
    rng=np.random.default_rng(20261231)
    count=0
    for n in (4,6,9,12):
        for k in (2,3,n-1):
            for r in sorted(set((k-1,n-k+1))):
                for p in (1.02,1.1,1.2,4/3,2,4,6,11,40):
                    test(n,k,r,p,rng)
                    count+=1
    print(count,"complement, projection and real/complex interpolation tests passed")
