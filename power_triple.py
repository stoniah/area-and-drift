"""Exact finite inequalities and Walsh block response checks.

Run with Python 3.11+ and the local companion haar_identity.py.
"""
from fractions import Fraction as Q
from haar_identity import eye, mm, tr, minor_derivative, add


def bound():
    a, b, c = Q(56, 55), Q(509, 512), Q(81, 40)
    assert a**127 < 10 and c*b**127 < Q(97, 100)
    assert 2000 * 97**1024 < 100**1024
    assert 2000 * 10**1024 * 2**128 < 128**511
    assert 2 < c-(c-1/c)/1000
    assert 2/b-b < a-(a-1/a)/1000
    print("All endpoint inequalities pass for d=128 and p=1024.")


def walsh_test(p):
    d = 4
    W = [[Q((-1)**((i & j).bit_count()), 2) for j in range(d)] for i in range(d)]
    zero, I = eye(d, 0), eye(d)
    R = [r+z for r, z in zip(W, zero)] + [z+r for r, z in zip(I, zero)]

    def compute(c, b, extra):
        slopes = [c, b, b, b]
        X = I+[[x*t for x in r] for t, r in zip(slopes, W)]
        if extra:
            X = [row+[int(i == d)] for i, row in enumerate(X)]
        Z, P = minor_derivative(X, p)
        P = [[Q(z, Z) for z in row] for row in mm(mm(R, P), tr(R))]
        for i in range(d):
            assert all(P[i+k][j] == 0 for k in (0, d) for j in range(2*d) if j % d != i)
            v = P[i+d][i+d]
            if extra and i == 0:
                assert v == P[0][0] == 1 and P[0][d] == P[d][0] == 0
            else:
                assert P[i][i] == 1-v and P[i][i+d] == v/slopes[i]
                assert P[i+d][i] == slopes[i]*(1-v)
        assert P[1][1] == P[2][2] == P[3][3]
        return P

    a, b, c = Q(5, 4), Q(4, 5), Q(7, 3)
    P = compute(c, b, False)
    M = add(P, compute(1/c, 1/b, False))
    total = add(M, compute(0, a, True))
    for i, t in enumerate([c, b, b, b]):
        v = P[i+d][i+d]
        L = t*(1-v)+v/t
        assert M[i][i] == M[i+d][i+d] == 1
        assert M[i][i+d] == M[i+d][i] == L
        det = total[i][i]*total[i+d][i+d]-total[i][i+d]*total[i+d][i]
        u = total[i+d][i+d]-1
        assert det == (4-L*L if i == 0 else 2-L*L-L*(a*(1-u)+u/a))
    print("Exact independent block checks pass for d=4, p =", p)


if __name__ == "__main__":
    bound()
    for p in (4, 6, 12):
        walsh_test(p)
