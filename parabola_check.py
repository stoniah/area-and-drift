"""Independent floating diagnostics for the parabola and fourth-order split.
NumPy 2.2.5, SciPy 1.15.3. No solver and no external inputs.
"""
from math import pi
import numpy as np
from scipy.special import j1, roots_legendre

a = pi/2
C = 1/a
K = (pi*pi+6)/(3*pi**3)
c = 1/6-C/8


def z(t):
    u = np.hypot(t, a)
    return np.exp(-1j*t)*(np.cos(u)+1j*t*np.sin(u)/u)


def profile(x):
    r = np.sqrt(x*(2-x))
    return a/2*(2-x)*j1(a*r)/r


def contacts(j):
    b = pi*j
    t = np.sqrt(b*b-a*a)
    lam = 4*b*b/(a*t**4)
    return t, lam


def dual(x, terms=65536):
    out = np.zeros_like(x)
    for k in range(0, terms, 512):
        j = np.arange(k+1, k+513)
        t, lam = contacts(j)
        # Re(conjugate of z(t) times (1-exp(-itx))).
        out += ((-1.)**j*lam) @ (np.cos(t)[:,None]-np.cos(np.outer(t,x-1)))
    # Absolute tail at most 2 * 4/(a*pi^2) * (1-1/4)^(-2) / terms.
    return out, 8/(a*pi*pi)*16/9/terms


def checks():
    r, w = roots_legendre(256)
    x = r+1
    mu = w*profile(x)
    assert np.all(mu>0) and abs(mu.sum()-1)<2e-13
    moments = [mu@(x**k) for k in range(1,5)]
    assert np.allclose(moments[:2],C,rtol=0,atol=2e-13)
    assert abs(moments[2]/3-moments[3]/12-K)<2e-13
    t, lam = contacts(np.arange(1,41))
    sample = np.r_[t,np.linspace(-150,150,703)]
    err = np.max(abs(1-np.exp(-1j*np.outer(sample,x))@mu-z(sample)))
    assert err<2e-12 and max(abs(z(sample)))<1+2e-14
    assert np.max(abs(abs(z(t))-1))<2e-14
    print("C, K, first multiplier, max transform error",C,K,lam[0],err)

    q = np.r_[np.linspace(-2,4,311),np.linspace(0,2,91)]
    val, tail = dual(q)
    gap = val-(2*q-q*q)
    assert np.min(gap)>-tail
    assert np.max(abs(gap[(q>=0)&(q<=2)]))<tail
    assert np.min(gap[(q<-.02)|(q>2.02)])>tail
    print("dual samples, maximum tail bound",len(q),tail)
    # Check pointwise interpolation recovery using only the two lower
    # bounds D(-v) >= max(-pi*v/4, -C/2) outside the equality interval.
    angles = np.linspace(-pi,pi,16001)
    for h in np.geomspace(.005,1,121):
        u = angles/h
        v = abs(u-1)-1
        lower = np.where(v<=0,2*u-u*u,np.maximum(-pi*v/4,-C/2))
        cost = h*angles**2*np.minimum(abs(angles),h)/6
        F = 2*h*np.sin(angles)-4*np.sin(angles/2)**2
        assert np.min(h*h*lower-F-cost)>-1e-13
    print("angle and scale pairs",len(angles)*121)

    # Signed density in Section 3, independently integrated in physical space.
    u = x/2
    y = u[:,None]+(1-u[:,None])*u[None,:]
    coef = lambda s: 2*np.cos(pi*s)-2/3
    d = np.sqrt(y*y-u[:,None]**2)
    kernel = a*y*j1(a*d)/d
    density = coef(u)-(1-u)*((kernel*coef(y))@(w/2))
    psi = w/2*density
    assert abs(psi.sum())<2e-13
    V = np.cos(np.outer(t,u))@psi
    assert np.max(abs(V-np.eye(1,len(V))[0]))<2e-12
    gain = (1-u*u)@psi
    assert abs(gain-lam[0])<2e-13
    print("signed mass, first cosine, highest absolute leakage, gain",
          psi.sum(),V[0],np.max(abs(V[1:])),gain)
    # The unperturbed profile realizes the upper-limit expansion.
    for s in [.2,.05,.01,.003]:
        p = z(s)
        h = p.imag/C
        E = (2*p.real-p.imag**2/C)/h**4
        assert 2*p.real>=C*h*h+(c*C-2/81)*h**4/(1-c*h*h)
        print("s, ratio, fourth term",s,p.imag**2/(2*p.real),E)
    assert abs(E-K)<1e-5


if __name__=="__main__":
    checks()
