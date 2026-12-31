"""Stress the diagonal-orbit reduction, using NumPy and exact rational margins."""
from fractions import Fraction as Q
from math import factorial
import numpy as np


def checks():
    # Bound exp(3/2) by seven terms after the constant and a geometric tail.
    t = Q(3, 2)
    top = sum(t**j/factorial(j) for j in range(8)) + t**8/factorial(8)/(1-t/9)
    assert top < Q(449,100) and (top-1/top)/2 < Q(15,7)
    assert top**2 < 21
    for x, bound in [(Q(3,4),Q(52,100)),(Q(6,5),Q(69,100))]:
        assert sum(x**j/factorial(j) for j in range(5))*(1-bound)>1
    assert Q(5,7)*Q(134,100)**2 < Q(129,100)
    assert Q(3,5)*Q(134,100)**2 < Q(108,100)
    assert Q(1,5)*Q(134,100)/Q(52,100) < Q(52,100)
    assert Q(2,7)*Q(134,100)/Q(69,100) < Q(56,100)


def test(a, seed, n=40000):
    rng = np.random.default_rng(seed)
    x = 1/(1+np.exp(rng.uniform(-24,24,n)))
    w = np.stack([x,1-x,np.ones(n)],axis=1)
    d = rng.uniform(0,8,(n,3))
    c = rng.normal(size=(n,3))
    d[:n//4,:2] *= .0001
    d[n//4:n//2,2] = 1.5
    k = 2**((1-a)/2)
    p = a+1
    theta = a*2/p
    U = np.sinh(d)*np.sinh(a*d)
    V = np.cosh(d)*np.cosh(a*d)
    weights = w**(p/2)
    P = (w[:,:2]*np.cosh(2*d[:,:2])).sum(1)
    v = (w[:,:2]**a*np.cosh(2*a*d[:,:2])).sum(1)
    E = (weights[:,:2]*np.cosh(p*d[:,:2])).sum(1)
    assert np.all(v+1e-10 >= np.cosh(a*np.arccosh(P)))
    assert np.all(v <= k*k*(E/k)**theta*(1+1e-12))
    up = (weights[:,:2]*U[:,:2]).sum(1)
    vp = (weights[:,:2]*V[:,:2]).sum(1)
    z = d[:,2]
    C = np.sinh((1+2*a)*z)/np.sinh(z)
    K = np.sinh(a*z)/np.sinh(z)
    L = V[:,2]/np.sinh(z)**2
    assert np.all(v < C+2*K*vp+2*L*up)
    D = 2*(P-np.cosh(2*z))
    G = 2*(v-np.cosh(2*a*z))
    assert np.all((D<0) | (G>=0))
    low = 16*(up+U[:,2])*(vp+V[:,2])
    assert np.all(low+D*G>0)
    # Independent factorization of the unbalanced trace terms.
    A = 2*(weights*np.cosh(p*(c+d))).sum(1)
    B = 2*(weights*np.cosh(p*(c-d))).sum(1)
    X = 2*(weights*np.cosh(p*c+(a-1)*d)).sum(1)
    Y = 2*(weights*np.cosh(p*c-(a-1)*d)).sum(1)
    assert np.all(A*B*(1+1e-12) >= X*Y+low)
    print(f"a={a:.9f} cases={n} adverse={(D*G<0).sum()} min ratio={np.min(1+D*G/low):.8f}")


if __name__ == "__main__":
    checks()
    for a in [.167278434089247,.17,.19,.2,.24,.25,.3,.35,.4]:
        test(a, 5411)
