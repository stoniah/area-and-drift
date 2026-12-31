"""Numerical checks of the peak classification on consecutive triples."""
import numpy as np
from numpy.polynomial import Chebyshev as Cheb


def test(n,w):
    c = np.zeros(n+2)
    c[0] = 1
    c[n-1:] = -w
    coef = np.correlate(c,c,mode="full")[len(c)-1:]
    coef[1:] *= 2
    P = Cheb(coef)
    roots = P.deriv().roots()
    real = roots.real[(abs(roots.imag)<1e-8) & (abs(roots.real)<1)]
    candidate = real[P.deriv(2)(real)<0]
    score = P(candidate)
    if n==2:
        assert len(candidate)<=1
        return
    first = candidate[candidate>=np.cos(np.pi/(n-1))-1e-11]
    assert len(first)==1,(n,w,first)
    bound = P(first[0])
    if n%2==0:
        bound = max(bound,P(-1.))
    else:
        assert P(-1.) < bound+1e-11
    assert np.max(score) < bound+1e-10,(n,w,score,bound)


if __name__ == "__main__":
    rng = np.random.default_rng(5402)
    count=0
    for n in list(range(2,31))+[37,38,53,54]:
        for w in rng.dirichlet([.8,.7,.8],size=100):
            test(n,w)
            count += 1
    print("Stationary-point polynomial checks:", count)
