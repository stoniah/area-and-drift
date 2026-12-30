"""Exact block checks at small dimensions, using only the standard library."""
from fractions import Fraction as Q
from itertools import combinations
from haar_identity import eye, det, mm, add, tr, minor_derivative


def divided(A, z):
    return [[Q(x, z) for x in row] for row in A]


def inverse(A):
    d = len(A)
    return [[Q(det(A[:i]+[eye(d)[j]]+A[i+1:]), det(A)) for i in range(d)]
            for j in range(d)]


def subdet(A, rows, cols):
    return det([[A[i][j] for j in cols] for i in rows])


def gradient(A, p, omit=False, check=False):
    """Transposed derivative divided by p. Integer even p only."""
    d = len(A)
    Z = 1
    H = eye(d, 0)
    if check:
        U = inverse(A)
        assert mm(U, A) == eye(d)
    for j in range(1, d+1):
        for rows in combinations(range(int(omit), d), j):
            for cols in combinations(range(d), j):
                m = subdet(A, rows, cols)
                Z += m**p
                G = eye(d, 0)
                for i in rows:
                    for k in cols:
                        G[k][i] = m**(p-1)*subdet(A[:i]+[eye(d)[k]]+A[i+1:], rows, cols)
                H = add(H, G)
                if check and 2*j > d and j < d:
                    r = sorted(set(range(d))-set(cols))
                    c = sorted(set(range(d))-set(rows))
                    y = subdet(U, r, c)
                    T = eye(d, 0)
                    for i in r:
                        for k in c:
                            T[k][i] = y**(p-1)*subdet(U[:i]+[eye(d)[k]]+U[i+1:], r, c)
                    assert G == add(divided(U, Q(1, m**p)) if m else eye(d, 0),
                                    mm(mm(U, T), U), -det(A)**p)
    return Z, H


def test(d, p):
    I, Z = eye(d), eye(d, 0)
    E = eye(d, 0)
    E[0][0] = 1
    D = add(I, E, -1)
    # A nonsymmetric orthogonal matrix from a reflection and a cyclic shift.
    u = [[Q(i+1)] for i in range(d)]
    J = add(I, mm(u, tr(u)), -2/mm(tr(u), u)[0][0])
    R = J[1:]+J[:1]
    assert mm(R, tr(R)) == I
    T = [r+z for r, z in zip(R, Z)]+[z+i for z, i in zip(Z, I)]
    v = Q(5, 4)
    V = [a+b for a, b in zip(eye(d, -v), I)]
    A = add(eye(d, 2), R, Q(1, 7))
    B = add(I, tr(R), Q(2, 11))
    C = add(D, D, Q(3, 5))
    Y = mm(A, R)
    M = mm(tr(R), B)
    F = mm(add(C, E), R)
    total = eye(2*d, 0)
    for i, (frame, G) in enumerate([(I+Y, Y), (M+I, M), (I+F, F)]):
        if i == 2:
            frame = [row+[int(j == d)] for j, row in enumerate(frame)]
        z, P = minor_derivative(frame, p)
        z2, H = gradient(G, p, omit=(i == 2), check=True)
        assert z == z2
        total = add(total, divided(mm(mm(T, P), tr(T)), z))
        if i == 0:
            H1 = divided(mm(R, H), z)
        elif i == 1:
            H2 = divided(mm(H, tr(R)), z)
        else:
            H3 = divided(mm(R, H), z)
            assert mm(H3, E) == Z
    def response(A, H, J):
        return mm(J, add(I, mm(H, A), -1)), mm(J, H)
    a, b = response(A, H1, add(A, I, -v))
    f, e = response(B, H2, add(I, B, -v))
    g, h = response(C, H3, add(C, I, -v))
    left = add(add(a, e), g)
    right = add(add(add(b, f), h), E)
    assert mm(V, total) == [x+y for x, y in zip(left, right)]


if __name__ == "__main__":
    for d in (2, 3, 4):
        for p in (4, 6, 8):
            test(d, p)
    print("9 exact projection sums and complementary minor derivative tests passed")
