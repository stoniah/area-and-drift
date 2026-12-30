"""Numerical cross-checks for the quartic trace theorem.

The direct minor calculation never fits an optimal basis. Gram matrices
are fitted independently by solving their matrix stationarity equations.
"""
import numpy as np
from scipy.optimize import least_squares


def projection(A, B):
    X = A @ B
    a, b = X.T
    D = np.outer(a, b) - np.outer(b, a)
    return B @ (2*np.stack([D**3 @ b, -(D**3 @ a)]) / np.sum(D**4)) @ A


def gram_fit(A, B, p):
    Z = A @ B
    k = Z.shape[1]
    i, j = np.triu_indices(k)
    on = (i == j)

    def gauge(t):
        R = np.zeros((k, k))
        R[i, j] = t
        R[np.diag_indices(k)] = np.exp(t[on])
        return R

    def residual(t):
        X = Z @ gauge(t)
        return (k * X.T @ ((X @ X.T)**(p-1)) @ X - np.eye(k))[i, j]

    t = np.linalg.inv(np.linalg.cholesky(Z.T @ Z).T)[i, j]
    t[on] = np.log(t[on])
    U = Z @ gauge(t)
    t[on] -= np.log(np.sum((U @ U.T)**p))/(2*p)
    r = least_squares(residual, t, xtol=2e-14, ftol=2e-14, gtol=2e-14)
    assert np.max(abs(r.fun)) < 2e-11, (k, p, r.fun, r.x)
    C = B @ gauge(r.x)
    X = A @ C
    H = X @ X.T
    L = k * X.T @ (H**(p-1)) @ A
    return C, L, H


def test(A, B, C, p):
    X, L, H = gram_fit(A, B, p)
    Y, D, K = gram_fit(A, C, p)
    U, V = L @ Y, D @ X
    G, J = H**(p-1), K**(p-1)
    k = X.shape[1]
    gap = k-np.trace((X @ L) @ (Y @ D))
    assert gap > -1e-10
    res = [abs(np.sum(H**p)-1), abs(np.sum(K**p)-1)]
    parts = np.array([k*np.sum((G-J)*(H-K)), np.sum((U-V.T)**2),
                      k*np.sum(G*K)-np.sum(U*U), k*np.sum(J*H)-np.sum(V*V)])/2
    assert min(parts) > -2e-10
    res.append(abs(parts.sum()-gap))
    if k == 2 and p == 4:
        P, Q = projection(A, B), projection(A, C)
        for R, T in [(P, X @ L), (Q, Y @ D)]:
            res.append(np.linalg.norm(R-T))
        lower = .75*np.sum((H*abs(H)-K*abs(K))**2)
        direct = 2-np.trace(P @ Q)
        assert direct + 2e-10 >= lower
        res.append(abs(direct-gap))
    return max(res)


def run():
    rng = np.random.default_rng(5152)
    for k, p, count in [(2, 4, 420), (3, 4, 32), (3, 6, 32), (4, 6, 32)]:
        out = []
        for i in range(count):
            n = k + 1 + (i % 7)
            A = (np.eye(n) if i % 2 == 0 else
                 np.vstack([np.eye(n), rng.normal(size=(n, n))]))
            B, C = [np.linalg.qr(rng.normal(size=(n, k)))[0] for _ in range(2)]
            if i % 6 == 0:
                B[:n-k] = 0
                B[n-k:] = np.eye(k)
            if i % 5 == 0:
                C = B+1e-5*C
            out.append(test(A, B, C, p))
        print(f"k={k} p={p} pairs={count} max residual {max(out):.3g}")
        assert max(out) < 2e-10
    I = np.eye(3)
    B = I[:, :2]
    P = projection(I, B)
    for t in (1., .5, .25, .125, .0625):
        S = B.copy()
        S[2, 0] = t
        gap = 2-np.trace(P @ projection(I, S))
        assert abs(gap-t**4/(1+t**4)) < 5e-16
        print(f"t={t:.4f} gap/t^4={gap/t**4:.8f}")


if __name__ == "__main__":
    run()
