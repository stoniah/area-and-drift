"""Minimum supports for rank-one averages in codimension two.
Exact rational end-to-end checks for k=3,4 and floating-point
diagnostics of the quotient construction for k=3,...,60.
"""
from itertools import combinations

import numpy as np
from sympy import Matrix, Rational as Q, eye, zeros


def wedge(A):
    return Matrix([A[i, 0]*A[j, 1]-A[i, 1]*A[j, 0]
                   for i, j in combinations(range(A.rows), 2)])


def skew(z, n):
    S = zeros(n)
    for x, (i, j) in zip(z, combinations(range(n), 2)):
        S[i, j], S[j, i] = x, -x
    return S


def exact(k):
    m, n = 4, k+2
    assert k in (3, 4)
    c = Q(k, m-1)
    a = Q(1, m-1) if k % 2 else Q(0)
    X, Y = [], []
    for u, v in [(1, 0), (0, 1), (-1, 0), (0, -1)]:
        xi = Matrix([[1, u, v, 0], [0, -v, u, 1]])
        yi = Matrix([[c, 0], [(1-c)*u, -(1-a)*v], [(1-c)*v, (1-a)*u], [0, a]])
        X.append(xi[:, :3+k % 2])
        Y.append(yi[:3+k % 2, :])
        assert X[-1]*Y[-1] == eye(2)
    X, Y = Matrix.vstack(*X), Matrix.hstack(*Y)
    B = eye(2*m)-Q(m-1, m)*X*Y
    # Use n independent columns of B as quotient coordinates.
    J = B[:, list(B.rref()[1])]
    U = (J.T*J).inv()*J.T*B
    assert U.rows == n and J*U == B and U*X[:, 1:] == zeros(n, 2*m-n)
    frames = [U[:, 2*i:2*i+2] for i in range(m)]
    dual = [m*J[2*i:2*i+2, :] for i in range(m)]
    Z = Matrix.hstack(*map(wedge, frames))
    L = []
    for i, F in enumerate(frames):
        assert dual[i]*F == eye(2)
        H = Matrix.hstack(*F.T.nullspace())
        C = Matrix.hstack(*(wedge(H[:, [a, b]]) for a, b in combinations(range(n-2), 2)))
        assert (Z.T*C).rank() == m-1
        ell = wedge(dual[i].T)
        d, free = (Z.T*C).gauss_jordan_solve(eye(m)[:, i]-Z.T*ell)
        L.append(ell + C*d.subs({v: 0 for v in free}))
    L = Matrix.hstack(*L).T
    assert L*Z == eye(m)
    R = eye(Z.rows)-Z*L
    G = L.T*L+R.T*R
    assert G.is_positive_definite and G*Z == L.T
    result = zeros(n)
    for i, F in enumerate(frames):
        # Obtain the normalized response from G by exterior differentiation.
        q = skew(Z[:, i], n)*skew(G*Z[:, i], n).T
        assert q == F*dual[i] and q*q == q
        # Independently differentiate complementary minors after Hodge star.
        T = Matrix.hstack(*F.T.nullspace())

        def star(A):
            return Matrix([(-1)**(a+b-1)*A[[j for j in range(n) if j not in (a, b)], :].det()
                           for a, b in combinations(range(n), 2)])

        z = star(T)
        cost = (z.T*G*z)[0]
        P = zeros(n)
        for a in range(n):
            for b in range(n):
                changed = T.copy()
                changed[a, :] = T[b, :]
                # Separate out the constant term from minors omitting row a.
                absent = T.copy()
                absent[a, :] = zeros(1, k)
                P[b, a] = (z.T*G*(star(changed)-star(absent)))[0]/cost
        assert P == eye(n)-q.T
        result += P/m
    assert result.rank() == 1 and result.trace() == k
    print("Exact k", k, "planes", m, "rank", result.rank(),
          "Gram dimension", G.rows, "determinant", G.det())


def numerical(k):
    n, m = k+2, (k+5)//2
    t = np.arange(m)*2*np.pi/m
    a = 1/(m-1) if k % 2 else 0
    c = k/(m-1)
    X, Y = [], []
    for u, v in zip(np.cos(t), np.sin(t)):
        X.append(np.array([[1, u, v, 0], [0, -v, u, 1]])[:, :3+k % 2])
        Y.append(np.array([[c, 0], [(1-c)*u, -(1-a)*v],
                           [(1-c)*v, (1-a)*u], [0, a]])[:3+k % 2])
    X, Y = np.vstack(X), np.hstack(Y)
    B = np.eye(2*m)-(1-1/m)*X @ Y
    U = np.linalg.qr(X[:, 1:], mode="complete")[0][:, -n:].T
    J = B @ U.T
    assert np.linalg.norm(J @ U-B) < 1e-10
    mean = np.zeros((n, n))
    for j in range(m):
        q = m*U[:, 2*j:2*j+2] @ J[2*j:2*j+2]
        assert np.linalg.norm(q @ q-q) < 1e-9
        mean += (np.eye(n)-q.T)/m
    sv = np.linalg.svd(mean, compute_uv=False)
    assert abs(np.trace(mean)-k) < 1e-9 and sv[1] < 1e-10
    return sv[1]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    exact(3)
    exact(4)
    print("58 numerical checks, maximum second singular value",
          format(max(numerical(k) for k in range(3, 61)), ".3g"))
