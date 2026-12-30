"""Evaluate the fourth-order profile, and check its discrete saddle.
This computes the limiting function, not x_min for a fixed positive height.
NumPy 2.2.5, SciPy 1.15.3. All reported errors are floating diagnostics.
"""
from math import pi
import numpy as np
from scipy.special import roots_legendre, j1
from scipy.optimize import brentq

a = pi/2
C = 1/a
K = 1/(3*pi)+2/pi**3
Lmax = K-1/(2*pi)


def table(n):
    b = pi*np.arange(1,n+1)
    t = np.sqrt(b*b-a*a)
    p = a*a/b**2
    lam = 4*b*b/(a*t**4)
    return b,t,p,lam


def f_df(u,p):
    x = u-np.rint(u)
    r = np.abs(x)
    q = np.maximum(0,r-p/2)
    return ((1-p)*r*r-q*q)/2, (1-p)*x-q*np.sign(x)


def solve(u):
    b,t,p,lam = table(len(u))
    def grad(alpha):
        return 2*C*alpha-(t*lam)@f_df(u-t*alpha,p)[1]
    alpha = brentq(grad,-1.,1.,xtol=1.e-14)
    val,tan = f_df(u-t*alpha,p)
    B = tan-alpha*t*p
    L = C*alpha**2+lam@val
    assert -1.e-13<L<Lmax+1.e-13
    # Compare finite truncation with the finite dual using the exact
    # compensated quadratic coefficient of just these frequencies.
    c = lam@(t**2*p)/2
    h = brentq(lambda v: 2*c*v-(t*lam)@f_df(u-t*v,p)[1],
               -1.,1.,xtol=1.e-14)
    x,y = f_df(u-t*h,p)
    D = y-h*t*p
    assert abs((t*lam)@D)<5.e-13
    tau = np.rint(u+D/p)-u
    cost = (p*(1-p)*tau**2-2*(1-p)*D*tau-D**2)/2
    assert abs(lam@cost-c*h*h-lam@x)<2.e-13
    return L,alpha,B


def tail(n):
    return 1/(9*pi**3*n**3)


def odd_test():
    # Physical-space representation of an odd perturbation.
    b,t,p,lam = table(24)
    B = np.zeros(24)
    B[1:4] = [.03,-.007,.014]
    B[0] = -(t*lam)@B/(t[0]*lam[0])
    A = 2*(-1.)**np.arange(1,25)*B*b/t
    z,q = roots_legendre(120)
    u = (z+1)/2
    w = q/2
    v = u[:,None]+(1-u[:,None])*u[None,:]
    gap = np.sqrt(v*v-u[:,None]**2)
    def density(r):
        return np.sin(r[...,None]*b)@A
    kernel = a*u[:,None]*j1(a*gap)/gap
    sigma = density(u)-(1-u)*((density(v)*kernel)@w)
    assert abs((u*sigma)@w)<2.e-14
    obs = (-1.)**np.arange(1,25)*(np.sin(t[:,None]*u)@(w*sigma))
    print("odd mean and contact error",(u*sigma)@w,max(abs(obs-B)))
    assert max(abs(obs-B))<3.e-14
    # Test the derivative relation in (9) independently for this perturbation.
    D = np.r_[1+u,1-u]
    V = np.r_[w*sigma,-w*sigma]/2
    Z = -np.exp(-1j*np.outer(t,D))@V
    Zprime = 1j*np.exp(-1j*np.outer(t,D))@(D*V)
    rot = np.exp(1j*t)*(-1.)**np.arange(1,25)
    assert max(abs((rot*Zprime).real-(rot*Z).imag))<2.e-14


if __name__=="__main__":
    odd_test()
    n = 1024
    b,t,p,lam = table(n)
    assert solve(np.zeros(n))[0]==0.
    assert abs(solve(np.full(n,.5))[0]-Lmax)<tail(n)
    print("two extreme limits",1/(2*pi),K,"truncation bound",tail(n))
    rng = np.random.default_rng(20261231)
    for _ in range(60):
        u = rng.random(n)
        L = solve(u)[0]
        assert -1.e-14<=L-solve(u[:64])[0]<=tail(64)
    for height in (.11,.07,.05,.034,.021,.015,.006,.003):
        L,alpha,_ = solve((t/height)%1.)
        print("h, alpha, predicted coefficient",height,round(alpha,8),round(K-L,10))
