"""Independent high-precision and polynomial checks for the even resonances."""
import mpmath as mp
import numpy as np
from numpy.polynomial import Chebyshev as Cheb
mp.mp.dps = 70


def resonance(n):
    r = mp.mpf(1)/n
    s = mp.findroot(lambda x: mp.cot(x/2)*(3-mp.cos(r*x))-r*mp.sin(r*x), 3)
    R = r*s
    m = (3-mp.cos(R))/(2*(1-mp.cos(s)))
    l = 2*r**2/(R*mp.sin(R))
    b = (l*(1-mp.cos(R))-r**2)/2
    h = 1-l*(1-mp.cos(s))
    x = [1-r, mp.mpf(1), 1+r]
    w = [(1+r)/4, m-mp.mpf(1)/2, (1-r)/4]
    def z(t):
        return mp.fsum(q*(1-mp.exp(-mp.j*t*v)) for q,v in zip(w,x))
    def dual(v):
        return (h + l*mp.re(-mp.exp(mp.j*s)*(1-mp.exp(-mp.j*s*v)))
                + b*(1-mp.cos(n*mp.pi*v)) - v*(2-v))
    C = m-r**2/2
    eps = mp.mpf("1e-52")
    assert min(h,l,b) > 0 and min(w)>0
    assert abs(z(s)+mp.exp(-mp.j*s)) < eps and abs(z(n*mp.pi)-1) < eps
    assert abs(C-h*m-l-b) < eps
    for i in [1,2]:
        assert abs(mp.fsum(q*v**i for q,v in zip(w,x))-C) < eps
    for v in x:
        assert abs(dual(v)) < eps and abs(mp.diff(dual,v)) < eps
        assert mp.diff(dual,v,2)>0
        for sign in (-1,1):
            for d in (mp.mpf('1e-4'), mp.mpf('1e-10'), mp.mpf('1e-20')):
                assert dual(v+sign*r*d) > 0
    if n==2:
        assert abs(m-(3+2*mp.sqrt(2))/8)<eps
    return float(R), float(m), float(C), np.array([float(a) for a in w])


def extrema(n, R, m, w):
    # Square the Fourier modulus by convolution. It is polynomial in cos(t/n).
    c = np.zeros(n+2)
    c[0] = m
    c[n-1:] = -w
    coef = np.correlate(c,c,mode="full")[len(c)-1:]
    coef[1:] *= 2
    poly = Cheb(coef)
    roots = poly.deriv().roots()
    real = roots.real[(abs(roots.imag)<1e-8) & (abs(roots.real)<1)]
    points = np.r_[real,-1.,1.]
    score = poly(points)
    assert max(score) < 1+1e-10
    contacts = np.sort(points[abs(score-1)<1e-9])
    np.testing.assert_allclose(contacts,[-1.,np.cos(R)],rtol=0,atol=2e-10)
    return len(real), 1-max(score[score<1-1e-9])


if __name__ == "__main__":
    print("N, cap, efficiency, interior stationary points, squared gap at next stationary value")
    previous = 1
    for n in list(range(2,42,2))+[64,100,500,1000,10000]:
        R,m,C,w = resonance(n)
        assert .5 < C < m < previous
        previous = m
        if n <= 100:
            count, gap = extrema(n,R,m,w)
            print(n, f"{m:.12f}", f"{C:.12f}", count, f"{gap:.6g}")
        else:
            print(n, f"{m:.12f}", f"{C:.12f}", "high-precision checks only")
