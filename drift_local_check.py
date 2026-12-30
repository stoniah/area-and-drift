"""Adversarial finite checks of row residuals and sparsity scale.

Uses NumPy 2.2.5. No dependence on approximating the infinite maximizing
law. The unit normals used for a stress test need not be the optimal ones.
"""
import numpy as np
from drift_fft import solve

def check(B,s,t,ks,zs):
    P=np.eye(len(s))-B
    assert np.min(P)>-1e-14
    H=(B+B.T)/2
    tol=3e-11
    assert np.linalg.eigvalsh(H)[0]>-tol
    assert np.linalg.norm(B,2)<=1+tol
    assert abs(s @ s-1)<tol and np.min(s)>=0
    assert np.linalg.norm(H @ s)**2<=s @ B @ s+tol
    good=s>0
    mm=[(A @ s)[good]/s[good] for A in (P,P.T)]
    assert np.linalg.norm(((mm[0]+mm[1]-2)*s[good])+2*(H @ s)[good])<tol
    for A in (P,P.T):
        assert np.all((A @ s)[~good]<=-2*(H @ s)[~good]+tol)
    for k,z in zip(ks,zs):
        v=s*np.exp(-1j*k*t)
        q=v.conj() @ B @ v
        for sign,A in [(1,P),(-1,P.T)]:
            v1=s*np.exp(-1j*sign*k*t)
            eta=A[good,:]*s[None,:]/s[good,None]
            diffs=sign*(t[None,:]-t[good,None])
            m=(eta*np.exp(-1j*k*diffs)).sum(axis=1)
            assert abs((s[good]**2) @ m-(1-q))<tol
            out=(1-z)*v1-A @ v1
            assert np.linalg.norm(out[good]-(1-z-m)*v1[good])<tol
            partial=np.linalg.norm(s[good]*(1-z-m))**2
            assert partial<=np.linalg.norm(out)**2+tol
            assert np.linalg.norm(out)**2<=2*(1-(np.conjugate(z)*q).real)+tol

def run():
    rng=np.random.default_rng(31122026)
    ks=[1,2,-3,7,9,16,101]
    for j in range(120):
        n=rng.integers(3,29)
        W=rng.exponential(size=(n,n))*(rng.random((n,n))<.32)
        np.fill_diagonal(W,0)
        B=np.diag((W.sum(axis=0)+W.sum(axis=1))/2+rng.random(n)*.01)-W
        u=rng.lognormal(sigma=1.1,size=n)
        B=u[:,None]*B*u[None,:]
        B/=np.linalg.norm(B,2)
        assert np.linalg.norm(B @ B.T-B.T @ B)>1e-12 or np.allclose(B,B.T)
        s=rng.random(n)
        if j%2==0:
            s[::3]=0
        if j%3==0:
            s[1]=1e-13
        s/=np.linalg.norm(s)
        t=rng.uniform(-np.pi,np.pi,n)
        check(B,s,t,ks,np.exp(1j*rng.normal(size=len(ks))))
    print("120 nonuniform matrices and both row conventions checked.")
    B=np.array([[.75,-.5],[0,.75]])
    v=np.array([1.,-1.])/np.sqrt(2)
    assert np.isclose(v @ B @ v,1) and np.isclose(np.linalg.norm(B @ v-v),.25)
    print("Numerical-radius residual obstruction checked.")
    print("n   max_degree   edges   n^2 * estimated_deficit")
    for n in (16,32,64,128,256):
        p,_,_,cert=solve(n,tau=1.,it=7000,tol=1.e-11)
        # Exclude tiny floating noise before counting edges.
        p[p<1e-12]=0
        p/=p.sum()
        idx=np.arange(n)
        P=p[(idx[None,:]-idx[:,None])%n]
        B=np.eye(n)-P
        B/=np.linalg.norm(B,2)
        t=2*np.pi*idx/n
        s=np.ones(n)/np.sqrt(n)
        zs=np.array([1-p @ np.exp(-1j*k*t) for k in ks])
        check(B,s,t,ks,zs/abs(zs))
        v=s*np.exp(-1j*t)
        y=(v.conj() @ B @ v).imag
        assert y>=cert[0]-1e-7
        deg=np.sum(B<0,axis=1)
        print(n,max(deg),sum(deg),round(n*n*(.633545252-y),6))

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    run()
