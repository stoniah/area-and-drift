"""Numerical tests for balanced odd-cycle extremizers. NumPy only."""
from math import cos, pi, sqrt
import numpy as np


def example(q, m, nplus):
    assert q >= 3 and q % 2 == 1 and 0 < nplus < m
    labels = np.repeat(np.arange(q), m)
    s = np.tile(np.where(np.arange(m) < nplus, 1, -1), q)
    r = (2*nplus-m)/m
    assert abs(r) <= .5
    p = (1+r*s)/2
    joint = (1+r*(s[:, None]+s))/4
    edges = joint/np.outer(p, p)/m
    E = np.where((labels[None, :]-labels[:, None]) % q == 1, edges, 0)
    S = (E+E.T)/2
    K = (-1)**((q-1)//2)*np.outer(s, s)*(E-E.T)/2
    P = S+K
    assert np.min(P) >= -1e-14 and np.allclose(P.sum(1), 1)
    assert np.allclose(P.sum(0), 1)
    M = 1/(1+cos(pi/q))
    B = M*(np.eye(len(P))-P)
    x = s*(-1.)**(((q-1)//2)*labels)*np.exp(-1j*labels*(pi-pi/q)/2)/sqrt(len(s))
    assert abs(np.vdot(x, B @ x).imag-sqrt(M/2)) < 1e-12
    assert abs(np.linalg.norm(M*K, 2)-sqrt(M/2)) < 1e-12
    assert np.linalg.eigvalsh(np.eye(len(P))-S)[1] > 1e-5
    op = np.linalg.norm(B, 2)
    if r:
        assert op > 1+1e-6
    else:
        assert abs(op-1) < 1e-12
    # Sample the full Hermitian family, independently of the reduction.
    w = max(np.linalg.eigvalsh((z*B+z.conjugate()*B.T)/2)[-1]
            for z in np.exp(1j*np.linspace(0, pi, 129)))
    assert abs(w-1) < 1e-12
    return op


if __name__ == "__main__":
    for q in (3, 5, 7, 9):
        for m, nplus in ((2, 1), (3, 2), (4, 3), (5, 2), (6, 3)):
            print(q, m, nplus, "operator norm", round(example(q, m, nplus), 9))
