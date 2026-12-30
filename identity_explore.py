"""Numerical outer approximation by cutting the unit disks at tangent angles."""
import numpy as np
from scipy.optimize import linprog


def optimize(N,m=None,tol=2e-8,steps=60,verbose=False,omit=False):
    if m is None:m=N//2
    x=2*np.pi*np.arange(1,N)/N
    g=np.exp(1j*np.outer(np.arange(1,m+1),x))
    c=1-g
    if omit:c[0,:]=0.
    A=np.vstack([np.ones(N-1),c.real])
    ix=np.arange(m+1)
    normals=np.ones(m+1,complex)
    # Row with index 0 is mass <=1, rows with k>0 are the support function cuts.
    for i in range(steps):
        sol=linprog(-g[0].imag,A_ub=A,b_ub=np.ones(len(A)),method='highs',
          options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
        if not sol.success:raise RuntimeError(sol.message)
        u=sol.x
        y=c@u
        err=abs(y)-1
        if verbose:print(i,len(A),-sol.fun,err.max())
        idx=np.where(err>tol)[0]
        if len(idx)==0:
            s=np.zeros(m+1,complex)
            np.add.at(s,ix,-sol.ineqlin.marginals*normals)
            return -sol.fun,u,s,y
        extra=y[idx]/abs(y[idx])
        A=np.vstack([A,(extra[:,None].conj()*c[idx]).real])
        ix=np.r_[ix,idx+1]
        normals=np.r_[normals,extra]
    raise ValueError('no convergence')
