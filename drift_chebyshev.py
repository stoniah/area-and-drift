"""Independent finite polynomial checks and branch integral diagnostics.
Run python3 -W error -B drift_chebyshev.py with mpmath 1.3.0 and numpy 2.2.5.
No data files or network. Floating-point checks do not certify all real inputs.
"""
from math import comb
import numpy as np
from numpy.polynomial.chebyshev import Chebyshev
import mpmath as mp
mp.mp.dps = 65
pi, sin, cos, tan = mp.pi, mp.sin, mp.cos, mp.tan


def law(n):
    a = pi/(2*n)
    M = cos(a)**n
    p = [mp.mpf(n)/2*mp.fsum((-1)**(k-1)*tan(a)**(2*k)/k*
          comb(j-1,k-1)*comb(n-j-1,k-1) for k in range(1,min(j,n-j)+1))
          for j in range(1,n)]
    assert min(p)>0 and abs(sum(p)-1)<1e-52
    mass = [M*v*(2-2*mp.mpf(j)/n) for j,v in enumerate(p,1)]
    return M,mass


def check(n,integral):
    M,mass = law(n)
    a = pi/(2*n)
    alpha = cos(a)
    ang = [mp.acos(cos(j*pi/n)/alpha) for j in range(1,n)]
    X = [mp.mpf(2*j)/n for j in range(1,n)]
    C = 1/(n*tan(a))
    assert abs(sum(mass)-M)+abs(mp.fdot(X,mass)-C)+abs(mp.fdot([x*x for x in X],mass)-C)<1e-52
    def z(t):
        return mp.fsum(w*(1-mp.exp(-mp.j*t*x)) for w,x in zip(mass,X))
    for j,t in enumerate(ang,1):
        assert abs(z(n*t)-(-1)**j*mp.exp(-mp.j*n*t))<1e-50
    # Compute stationary points on the full circle from autocorrelation of
    # the defect polynomial. This does not assume the contact formula.
    d = np.array([float(M)]+[-float(w) for w in mass])
    coeff = np.correlate(d,d,'full')[len(d)-1:]
    coeff[1:] *= 2
    P = Chebyshev(coeff)
    roots = P.deriv().roots()
    rows = np.array([-1.,1.]+[v.real for v in roots if abs(v.imag)<1e-7 and abs(v.real)<=1])
    assert abs(max(P(rows))-1)<1e-10
    targets = np.unique(np.round([float(cos(2*t)) for t in ang],12))
    active = rows[abs(P(rows)-1)<1e-9]
    assert len(active)==n//2==len(targets)
    assert max(abs(np.sort(active)-targets))<1e-8
    # Test the strictly positive first row in the locking criterion.
    rvals = list(range(n%2,n-1,2))
    tvals = ang[:n//2]
    A = mp.matrix([[cos(t*r) for t in tvals] for r in rvals])
    inv = A**-1
    assert min(inv[0,k] for k in range(len(rvals)))>0
    S = mp.matrix([[sin(t*r) for t in tvals[:(n-1)//2]] for r in rvals if r])
    deriv = mp.lu_solve(S,mp.matrix([r for r in rvals if r]))
    ones = inv*mp.matrix([1]*len(rvals))
    for j in range(len(deriv)):
        assert abs(deriv[j]-ones[j]/tan(tvals[j]))<1e-46
    ell = [sin(j*pi/n)**2/(alpha*n*sin(a)*(1-cos(t))) for j,t in enumerate(ang,1)]
    c0 = mp.mpf(2)/3
    c1 = min((1-sin(t)*cos(t)/t)/sin(t)**2 for t in tvals)
    assert c1>c0
    err = mp.mpf(0)
    for c in (c0,(c0+c1)/2):
        def f(t):
            return ((pi-t)*(1-c*sin(t)**2)+sin(t)*cos(t))/pi
        lam = [2*(v+w)*f(t)/sin(t)**2 for t,v,w in zip(ang,ell,ell[::-1])]
        assert min(lam)>0
        H = 2*c/(n*n*alpha**(n-1)*sin(a))
        assert abs(M*H+sum(lam)/n**2-C)<1e-51
        assert mp.fsum(w*t*abs(sin(n*t)) for w,t in zip(lam,ang))<2*n
        def gap(r):
            return r*r+n*n*(H-1)+mp.fsum((-1)**j*w*(cos(t*r)-cos(t*n))
                                  for j,(w,t) in enumerate(zip(lam,ang)))
        for r in rvals:
            assert abs(gap(r))+abs(mp.diff(gap,r))<1e-49 and mp.diff(gap,r,2)>0
        for j in range(5*n+1):
            assert gap(mp.mpf(j)/2)>-1e-49
        if integral:
            # Positive-cut integral for 2*(I-F). Use hyperbolic and
            # trigonometric representations of U independently of the nodes.
            split = mp.acosh(1/alpha)
            for r in [mp.mpf('.35'),n-mp.mpf('.45')]:
                def integrand(s):
                    if s<mp.mpf('1e-18'):
                        return mp.mpf(0)
                    x = alpha*mp.cosh(s)
                    if abs(x-1)<mp.mpf("1e-55"):
                        W = n
                    elif x>1:
                        W = mp.sinh(n*mp.acosh(x))/mp.sqrt(x*x-1)
                    else:
                        W = sin(n*mp.acos(x))/mp.sqrt(1-x*x)
                    sh = mp.sinh(s)
                    return (s*(1+c*sh**2)-sh*mp.cosh(s))*mp.cosh(r*s)/(W*sh**3)
                expected = 4*(1-(-1)**n*cos(pi*r))/(pi**2*sin(a))*mp.quad(
                    integrand,[0,split,1,5,50,400])
                err = max(err,abs(expected-gap(r)))
                assert err<mp.mpf('1e-15')
    return M,C,H,len(active),err


if __name__=="__main__":
    print("N cap efficiency second_slope peak_classes integral_abs_error")
    for N in [3,4,5,6,7,9,12,16,24,32,50,70]:
        diagnostic = N in [3,4,7,12]
        M,C,H,j,err = check(N,diagnostic)
        print(N,*(mp.nstr(v,13) for v in (M,C,H)),j,mp.nstr(err,4) if diagnostic else "-",flush=True)
