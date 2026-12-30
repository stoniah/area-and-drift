"""Numerical tests for Lewis position and oblique projections.

Run with Python 3.11, NumPy 2.2.5 and SciPy 1.15.3.
This checks finite identities and examples, not global quantifiers.
"""
import numpy as np
from scipy.optimize import least_squares

def scale(U,t):
    """Multiply every row by its length to the power t, fixing zero."""
    lengths=np.linalg.norm(U,axis=1)
    nonzero=lengths>0
    V=U.copy()
    V[nonzero]*=lengths[nonzero,None]**t
    return V

def plane(n,k,rng,i):
    a=rng.normal(size=(n,k))
    if i%4==0:
        a[:(n-k)//2+1]=0
    elif i%4==1:
        a[-1]*=1e-10
    return np.linalg.qr(a)[0]

def operator(W,p):
    U=scale(W,2/p-1)
    D=scale(W,1-2/p)
    assert np.linalg.norm(D.T @ U-np.eye(U.shape[1]))<1e-11
    return U @ D.T

def fit(L,X,p):
    """Solve the balance equations in Cholesky gauge with positive diagonal."""
    k=X.shape[1]
    A=L @ X
    i,j=np.triu_indices(k)
    diag=i==j
    def fromvec(x):
        G=np.zeros((k,k))
        G[i,j]=x
        G[np.diag_indices(k)]=np.exp(x[diag])
        return G
    def residual(x):
        U=A @ fromvec(x)
        W=scale(U,p/2-1)
        return (W.T @ W-np.eye(k))[i,j]
    r=np.linalg.cholesky(A.T @ A)
    v=np.linalg.inv(r.T)[i,j].copy()
    v[diag]=np.log(v[diag])
    res=least_squares(residual,v,xtol=1e-13,ftol=1e-13,gtol=1e-13,max_nfev=1000)
    assert np.max(abs(res.fun))<1e-9
    G=fromvec(res.x)
    B=X @ G
    U=L @ B
    D=scale(U,p-2)
    W=scale(U,p/2-1)
    P=B @ D.T @ L
    assert np.linalg.norm(P @ P-P)<1e-8
    return -np.linalg.slogdet(G)[1],P,W

def gap(P,Q,W,Z,p):
    k=W.shape[1]
    d=np.linalg.norm(W @ W.T-Z @ Z.T)**2/2
    g=k-np.trace(P @ Q)
    h=(2/p-1)**2
    assert abs(g-d)<=h*d+1e-8,(g,d,h)
    return g,d

def check():
    rng=np.random.default_rng(4431001)
    ps=(1.01,1.2,1.5,2.,2.2,4.,7.,50.)
    for p in ps:
        for i in range(500):
            n=int(rng.integers(3,18))
            k=int(rng.integers(1,n))
            W=plane(n,k,rng,i)
            Z=plane(n,k,rng,i+2)
            P=operator(W,p)
            Q=operator(Z,p)
            gap(P,Q,W,Z,p)
            assert np.linalg.norm(P.T-operator(W,p/(p-1)))<1e-10
        a=np.pi/4+.0001
        W=np.array([[np.cos(a)],[np.sin(a)]])
        Z=W[::-1]
        g,d=gap(operator(W,p),operator(Z,p),W,Z,p)
        assert abs(g/d-(1-(2/p-1)**2))<5e-8
    print("4000 normalized pairs, transpose identities and 8 near-sharp line tests passed")
    errors=[]
    for p in (1.3,1.8,2.,2.6,4.,6.):
        for i in range(10):
            L=rng.normal(size=(9,5))
            X,Y=rng.normal(size=(2,5,2))
            _,P,W=fit(L,X,p)
            _,Q,Z=fit(L,Y,p)
            gap(P,Q,W,Z,p)
            M=rng.normal(size=(5,5))
            dX=M @ X
            h=1e-5
            fd=(fit(L,X+h*dX,p)[0]-fit(L,X-h*dX,p)[0])/(2*h)
            errors.append(abs(fd-np.trace(P @ M)))
    assert max(errors)<2e-6
    print("60 independent optimizations in measurement subspaces")
    print("Maximum central derivative discrepancy",format(max(errors),".3g"))
    # Along a coordinate tilt the trace gap is |t|^p/(1+|t|^p).
    for p in (1.25,2.,3.,5.):
        X=np.eye(4)[:,:2]
        _,P,W=fit(np.eye(4),X,p)
        for t in (.3,.1,.03):
            Y=X.copy()
            Y[2,0]=t
            _,Q,Z=fit(np.eye(4),Y,p)
            g,d=gap(P,Q,W,Z,p)
            assert abs(g-t**p/(1+t**p))<1e-9
    print("12 coordinate tilts passed")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check()
