"""Two independent rational checks. Uses only Python's standard library."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial


def frame(a, b, c, d, e, f):
    # The ordered coordinates are 12, 34, 13, -24, 14, 23.
    assert a*b+c*d+e*f == 0
    return [[F(1), F(0)], [F(0), F(a)], [-F(f)/a, F(c)], [F(d)/a, F(e)]]


def left(X):
    # Direct gradient from row cofactors. No Hodge correction formula.
    g = [[F(0), F(0)] for x in X]
    total = F(0)
    for i, j in combinations(range(len(X)), 2):
        a, b = X[i]
        c, d = X[j]
        z = a*d-b*c
        total += z**6
        g[i][0] += d*z**5
        g[i][1] -= c*z**5
        g[j][0] -= b*z**5
        g[j][1] += a*z**5
    return [[x/total for x in row] for row in zip(*g)]


def mul(X, Y):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*Y)] for row in X]


def det(X):
    (a, b), (c, d) = X
    return a*d-b*c


def test_cycle():
    X = frame(5, 5, 12, 12, 13, -13)
    Y = frame(F(11, 2), F(50, 11), 12, 12, 13, -13)
    L, M = left(X), left(Y)
    assert mul(L, X) == mul(M, Y) == [[1, 0], [0, 1]]
    R = mul(L, mul(Y, mul(M, X)))
    gain = det(R)-1
    assert gain > F(1, 25000)
    print("Round trip minus one", gain)
    # Verify the trace gap independently by the compressed 2x2 map.
    gap = 2 - R[0][0] - R[1][1]
    assert gap < 0
    print("Scalar atomic gap", gap)


def test_angle():
    # Certify pi by Machin's identity, alternating power series.
    def atan(x, j):
        return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(j+1))

    p0 = 16*atan(F(1, 5), 9) - 4*atan(F(1, 239), 8)
    p1 = 16*atan(F(1, 5), 8) - 4*atan(F(1, 239), 9)
    assert F("3.14159") < p0 < p1 < F("3.14160")

    def cos(x, j):
        return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(j+1))

    lo, hi = F(".9553"), F(".9554")
    assert 3*cos(lo, 5)**2 > 1 > 3*cos(hi, 4)**2 > 0
    assert F(".275") < p0-3*hi < p1-3*lo < F(".276")
    assert p1**2/9 < F("1.1")
    print("Third resonance bounds passed")


if __name__ == "__main__":
    test_cycle()
    test_angle()
