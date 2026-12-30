"""Small-power rank loss. Standard library only, Python 3.11+.

The endpoint inequalities use exact fractions. The small direct derivative
test uses integer determinants and floating-point weights. It checks signs,
normalization and the rank of the average in the first example.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import copysign, isclose
from haar_identity import eye, det, mm, add


def bounds():
    for d, m, n, c, lower in [(4, 51, 50, 200, Q(13, 500)),
                              (8, 10, 9, 80, Q(13, 100)),
                              (32, 6, 5, 192, Q(22, 100))]:
        # Power 2n clears all half-powers.
        assert lower**(2*n)*c**(2*m) < (d-1)**(2*n)*d**(2*n-m)
        assert (d+1)*(1+lower) < c*lower
        print("rank", d, "below", d+1, "at power", Q(m, n))
    x = Q(9, 4)**50 / 8**24
    z = 18*x
    assert z < Q(1, 100)
    assert Q(9, 4)*(1-z) > 2
    assert Q(9, 10)*(1-z) > Q(4, 5)
    assert x+Q(9, 10)/(1-z)**2 < 1
    assert Q(2)/Q(4, 5)-Q(4, 5) < 2
    print("triple bounds pass at d=8, p=51/50")


def derivative(Y, p):
    n, k = len(Y), len(Y[0])
    P = eye(n, 0)
    Z = moment = 0.0
    for indices in combinations(range(n), k):
        a = [Y[i] for i in indices]
        m = det(a)
        if not m:
            continue
        w = abs(m)**p
        Z += w
        moment += w*(sum(i >= 4 for i in indices)-1)
        for j, i in enumerate(indices):
            for h in range(n):
                P[h][i] += copysign(abs(m)**(p-1), m)*det(a[:j]+[Y[h]]+a[j+1:])
    return [[x/Z for x in row] for row in P], moment/Z


def check(p, c):
    I = eye(4)
    H = [[(-1)**((i & j).bit_count()) for j in range(4)] for i in range(4)]
    W = [[a/2 for a in row] for row in H]
    J = [z+r for z, r in zip(eye(4, 0), W)]+[r+z for z, r in zip(eye(4, 0), W)]
    mean = eye(8, 0)
    for r in range(4):
        # Integer representative, graph slopes 1/c and one extra axis.
        X = [row+[0] for row in eye(4, 2*c)]+[row+[int(i == r)] for i, row in enumerate(H)]
        P, j = derivative(X, p)
        b = sum(mm(J, P)[i][i] for i in range(8))
        assert isclose(b, 3/c+(c-1/c)*j, abs_tol=1e-11)
        # With uniform slope the orbit consists of the four choices of axis
        # and their top-bottom swaps.
        swap = [[P[(i+4) % 8][(k+4) % 8] for k in range(8)] for i in range(8)]
        mean = add(mean, add(P, swap), 1/8)
    predicted = add(eye(8, 5/8), J, b/8)
    assert max(abs(x) for row in add(mean, predicted, -1) for x in row) < 1e-11
    if b > 5:
        mixed = add(eye(8, (1-5/b)*5/8), mean, 5/b)
        target = add(eye(8, 5/8), J, 5/8)
        assert max(abs(x) for row in add(mixed, target, -1) for x in row) < 1e-11
    print("p", p, "inverse slope", c, "trace", round(b, 10))
    return b


if __name__ == "__main__":
    import sys
    if not __debug__:
        raise RuntimeError('Enable assertions')
    bounds()
    if '--exact' in sys.argv:
        sys.exit(0)
    assert check(51/50, 200) > 5
    for p in (1.25, 4/3, 2, 4):
        for c in (3, 100):
            check(p, c)
