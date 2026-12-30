"""Exact rational certificates and small independent floating-point checks.

Run with Python 3.11+ and NumPy. No external data or random inputs.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, cos, pi, sin, sqrt

import argparse


def exact():
    x = Q(11, 10)
    assert 64 + x**12 + x**-12 < 66 * ((2 + x + 1/x)/4)**12
    assert Q(4, 5)**20 * 2**9 > 1

    def poly(a):
        return 32*a**11*(a-1) - a**23 + 1
    lo, hi = x, Q(6, 5)
    assert poly(lo) > 0 > poly(hi)
    for _ in range(65):
        mid = (lo + hi)/2
        if poly(mid) > 0:
            lo = mid
        else:
            hi = mid
    assert poly(lo) > 0 >= poly(hi) and hi - lo < Q(1, 10**19)
    for d, p, a, up, prod in ((16, 28, Q(25, 8), 32, 90),
                               (32, 12, Q(13, 4), 83, 244),
                               (64, 10, Q(13, 4), 16, 47)):
        upper = Q(0)
        for j in range(1, d):
            ell = min(j, d-j)
            upper += comb(d-2, j-1) * Q(ell, d)**(ell*(p-2)//2)
        upper *= a**p
        assert a*a < d
        assert upper < Q(up, 1000)
        assert (a-1/a)*upper < Q(prod, 1000) < a-3
        print(f"exact d={d} p={p} U={float(upper):.10f}, "
              f"trace excess > {a-3-Q(prod, 1000)}")
    return float((lo+hi)/2)


def response(X, p):
    """Differentiate all maximal minors independently via row replacement.

    No graph-coordinate formulas, nonzero-minor tests or matrix inverses.
    """
    n, k = X.shape
    subsets = np.array(list(combinations(range(n), k)))
    frames = X[subsets]
    minors = np.linalg.det(frames)
    weights = np.abs(minors)**p
    Z = weights.sum()
    signed = np.sign(minors) * np.abs(minors)**(p-1)
    grad = np.zeros_like(X)
    for j in range(k):
        modified = frames.copy()
        for i in range(k):
            modified[:, j, :] = np.eye(k)[i]
            np.add.at(grad[:, i], subsets[:, j], signed * np.linalg.det(modified))
    L = grad.T/Z
    assert np.linalg.norm(L  @  X-np.eye(k)) < 3e-11
    return Z**(1/p), L, subsets, weights/Z


def rot(theta):
    return np.array([[cos(theta), -sin(theta)], [sin(theta), cos(theta)]])


def small(stretch):
    R = np.array([[1., -1.], [1., 1.]])/sqrt(2)
    X = np.vstack((np.eye(2), R))
    _, L, _, _ = response(X, 12)
    Y = np.vstack((np.eye(2), R  @  np.diag([stretch, 1/stretch])))
    _, M, _, _ = response(Y, 12)
    P, S = X @ L, Y @ M
    assert np.linalg.norm(P-S) > 1e-3
    assert np.linalg.norm(P @ S-P) < 1e-12
    assert np.linalg.norm(S @ P-S) < 1e-12
    assert np.linalg.matrix_rank((P+S)/2, tol=1e-11) == 2
    print(f"root a={stretch:.14g}, common kernel error {np.linalg.norm(P @ S-P):.2e}")
    for p, A in [(12, R  @  np.diag([1.1, 1/1.1])), (1.1, rot(pi/4+0.07))]:
        area, L, _, _ = response(X, p)
        Y = np.vstack((np.eye(2), A))
        ratio = abs(np.linalg.det(L @ Y))*area/response(Y, p)[0]
        print(f"p={p} projection ratio {ratio:.12f}")
        assert ratio > 1+1e-6


def walsh(d):
    return np.array([[(-1)**((i & j).bit_count()) for i in range(d)]
                     for j in range(d)], dtype=float)/sqrt(d)


def average(P, W):
    """Average over translations and modulations, then over the swap."""
    d = len(W)
    out = np.zeros_like(P)
    for u in range(d):
        for v in range(d):
            S = np.eye(d)[np.arange(d)^u] * np.sign(W[v])
            U = np.zeros_like(P)
            U[:d, :d], U[d:, d:] = S, W @ S @ W
            assert np.allclose(U, np.rint(U)) and np.allclose(U @ U.T, np.eye(2*d))
            out += U @ P @ U.T
    return (out + np.roll(out, (d, d), axis=(0, 1))) / (2*d*d)


def cross_check(d, p, a):
    W, I = walsh(d), np.eye(d)
    zero = np.zeros_like(W)
    J = np.block([[zero, W], [W, zero]])
    D = I.copy()
    D[0, 0], D[1, 1] = 0, a
    X = np.column_stack((np.vstack((I, D @ W)), np.eye(2*d)[:, d]))
    _, L, subsets, weights = response(X, p)
    P = X @ L
    b = np.trace(J @ P)
    prob = weights[np.any(subsets == d+1, axis=1)].sum()
    assert abs(b - (d-2+a-(a-1/a)*prob)) < 1e-10
    check = ((d+1)*np.eye(2*d)+b*J)/(2*d)
    error = np.linalg.norm(average(P, W)-check)
    assert error < 1e-10
    print(f"small d={d} p={p} a={a} trace={b:.9f} orbit error={error:.2e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact", action="store_true", help="only rational checks (standard library)")
    args = parser.parse_args()
    root = exact()
    if args.exact:
        raise SystemExit(0)
    import numpy as np
    small(root)
    for example in ((2, 4, 3.25), (4, 8, 3.125), (8, 12, 3.25)):
        cross_check(*example)
