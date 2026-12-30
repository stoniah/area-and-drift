"""Exact small checks of weighted response identity (3), no inverse matrices."""
from itertools import combinations


def det(X):
    if len(X) == 1:
        return X[0][0]
    return sum((-1)**i * a * det([r[:i]+r[i+1:] for r in X[1:]])
               for i, a in enumerate(X[0]) if a)


def tr(X):
    return [list(r) for r in zip(*X)]


def mm(A, B):
    return [[sum(x*y for x, y in zip(a, b)) for b in tr(B)] for a in A]


def add(A, B, k=1):
    return [[x+k*y for x, y in zip(a, b)] for a, b in zip(A, B)]


def eye(n, scale=1):
    return [[scale*int(i == j) for j in range(n)] for i in range(n)]


def minor_derivative(X, p):
    # Return sum of pth powers of maximal minors and full unnormalized projection.
    n, k = len(X), len(X[0])
    out = eye(n, 0)
    value = 0
    for indices in combinations(range(n), k):
        a = [X[i] for i in indices]
        m = det(a)
        value += m**p
        if not m:
            continue
        for j, i in enumerate(indices):
            for h in range(n):
                out[h][i] += m**(p-1)*det(a[:j]+[X[h]]+a[j+1:])
    return value, out


def check(A, p):
    d = len(A)
    I = eye(d)
    R = I[1:]+I[:1]
    V = [[-x for x in r]+v for r, v in zip(R, I)]
    actual = eye(2*d, 0)
    values = []
    for r in range(d):
        X = [row+[0] for row in I]+[
            (row+[0] if j != r else [0]*d+[1]) for j, row in enumerate(A)]
        value, P = minor_derivative(X, p)
        assert mm(P, X) == [[value*x for x in row] for row in X]
        actual = add(actual, P)
        values.append(value)
    H, L = eye(d, 0), eye(d, 0)
    total = d
    for j in range(1, d):
        for rows in combinations(range(d), j):
            for cols in combinations(range(d), j):
                a = [[A[i][c] for c in cols] for i in rows]
                m = det(a)
                total += (d-j)*m**p
                for u, i in enumerate(rows):
                    for v, c in enumerate(cols):
                        h = m**(p-1)*det(a[:u]+[eye(j)[v]]+a[u+1:])
                        H[c][i] += h
                        L[c][i] += (d-j)*h
    assert total == sum(values)
    T = add(eye(d, 0), mm(A, H), -1)
    for i, val in enumerate(values):
        T[i][i] = val
    U = add(A, R, -1)
    left = add(mm(U, add(eye(d, total), mm(L, A), -1)), mm(T, A), -1)
    right = add(mm(U, L), T)
    assert mm(V, actual) == [x+y for x, y in zip(left, right)]


if __name__ == "__main__":
    for d in (2, 3, 4):
        for trial in range(3):
            A = [[(i*j+3*i+j+trial*i*i+2*trial*j*j) % 7 - 3
                  for j in range(d)] for i in range(d)]
            for p in (4, 6, 12):
                check(A, p)
    print("27 exact missing-row identities passed")
