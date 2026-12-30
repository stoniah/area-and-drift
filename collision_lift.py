"""Floating diagnostic of the lift at p=12. No interval certification.
Requires rank_window.py, NumPy 2.2.5, SciPy 1.15.3.
"""
import numpy as np
from scipy.optimize import brentq, root
from rank_window import proj

I = np.eye(2)
R = np.array([[1.,-1.],[1.,1.]])/np.sqrt(2.)
a = brentq(lambda x: 32*x**11*(x-1)-x**23+1, 1.01, 2.,xtol=1.e-15)
D = np.diag([a,1/a])
S = np.vstack([I,R@D])
K = np.vstack([I,-R])
W = np.column_stack([S,K])
initial = ((D-I)/2).ravel()
v = np.array([1.,.73])


def data(flat):
    A = flat.reshape(2,2)
    T = S+K@A
    L = A@v
    Y = np.column_stack([S,K@L])
    P = np.linalg.solve(W,proj(T,12)@W)
    Q,H = P[:2,:2],P[:2,2:]
    assert np.linalg.norm(Q+H@A-I)<1.e-12
    G = np.linalg.solve(W,proj(Y,12)@W)
    U = G[:2,2:]
    J = np.outer(v,L@G[2:,2:]/(L@L))
    assert np.linalg.norm(A@J-G[2:,2:])<1.e-12
    return T,Y,Q,H,U,J


def equation(flat,d):
    _,_,Q,H,U,J = data(flat)
    return ((1+d)*H-d*(Q@U-((1+d)*I+Q)@J)).ravel()


if __name__=="__main__":
    assert np.linalg.norm(proj(S,12)@K)<2.e-13
    assert np.linalg.norm(equation(initial,0.))<1.e-13
    dx = 1.e-6*np.eye(4)
    derivative = np.stack([(equation(initial+e,0.)-equation(initial-e,0.))/2.e-6
                           for e in dx],axis=1)
    print("root, singular values of numerical derivative",a,
          np.linalg.svd(derivative,compute_uv=False))
    for n in (100000,10000,5000,2000):
        d = 1/n
        sol = root(equation,initial,args=(d,),tol=1.e-12)
        residual = np.linalg.norm(equation(sol.x,d))
        assert residual<1.e-12
        T,Y,*_ = data(sol.x)
        avg = (proj(S,12)+proj(T,12)+d*proj(Y,12))/(2+d)
        sig = np.linalg.svd(avg,compute_uv=False)
        assert sig[1]>.95 and sig[2]<1.e-12
        assert abs(np.trace(avg)-2-1/(2*n+1))<2.e-13
        print("q, residual, singular values",2*n+1,residual,sig)
