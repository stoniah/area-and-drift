"""Independent series diagnostics using NumPy and SciPy.

The value from finitely many slope jumps overestimates the full value
in exact arithmetic. Floating-point comparisons have no directed rounding.
"""
from math import gcd
import numpy as np
from scipy.special import gammaln
from chord_test import formula


def prod(n, s):
    x = 1+s/n
    return np.exp(2*gammaln(x)-gammaln(x-0.5/n)-gammaln(x+0.5/n))


def pair(n, k):
    j = np.arange(1, k)*n//k
    # Values from the finite product. The reciprocal of the atom is
    # the sum over one full period.
    num = np.sin(np.pi*np.arange(n)/n)**2
    den = np.sin(np.pi*j/n)**2
    t = np.prod(1-num[:, None]/den, axis=1).sum()
    c0 = np.sinc(.5/n)**2*np.prod(1-np.sin(np.pi/(2*n))**2/den)
    cl = c0 * prod(n, 1)/prod(n, 0)
    cr = c0 * prod(n, -1)/prod(n, 0)
    jump = 2/np.pi*t*(1/cr-1/cl)
    assert 0 < cr < c0 < cl < 1 and jump > 0
    return 1/t, jump


def test():
    examples = np.array([formula(n,k)[:2] for n,k in [(2,1),(3,1),(7,2),(11,4),(17,5),(5,1)]])
    targets = 1/examples[:,0]
    estimate = np.full(len(targets), 2/np.pi)
    for n in range(3, 161):
        for k in range(1, (n+1)//2):
            if gcd(n,k) != 1:
                continue
            atom, jump = pair(n,k)
            estimate -= jump * np.maximum(targets-atom, 0)
        if n in [10, 20, 40, 80, 160]:
            error = estimate-examples[:,1]
            print(n, "value excess", np.round(error, 8))
            assert np.min(error) > 0
    assert np.max(error) < .02


if __name__ == "__main__":
    test()
