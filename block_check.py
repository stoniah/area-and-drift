"""Numerical diagnostics for (1)–(4) of strict-block.md and exact mixture checks.

Run with Python 3 and NumPy. Uses a C^3 cutoff in place of the smooth cutoff.
The local test functions here probe the extension, not the four-plane example.
"""
from fractions import Fraction as F
import numpy as np
from numpy.linalg import norm
from numpy import trace as tr

if not __debug__:
    raise RuntimeError("Run without -O")

rng = np.random.default_rng(8158)
I = np.eye(4)
M = rng.standard_normal((4, 4))
M = (M + M.T) / norm(M + M.T)
eps = 2.e-6
worst = {}


def check(name, value, limit):
    assert 0 <= value <= limit, (name, value, limit)
    worst[name] = max(worst.get(name, 0), value)


def block(A, D, freq):
    """Spectral derivatives along A + tD. The last field is chi Q_h(S,W)."""
    a, U = np.linalg.eigh(A)
    cost = tr(A - A @ A)
    if cost >= 1/16 or sum(a > 0.5) != 2:
        return 0., 0*I, 0., norm(D)**2, 0.
    S = U[:, 2:] @ U[:, 2:].T
    X = U.T @ D @ U
    gap = a[None, 2:] - a[:2, None]

    def divided(H):
        Y = np.zeros_like(H)
        Y[:2, 2:] = H[:2, 2:] / gap
        return Y + Y.T

    W = divided(X)
    N = X.copy()
    N[:2, 2:] = 0
    N[2:, :2] = 0
    # S'' from S^2 = S and AS = SA. Rows in the lower cluster come first.
    J = W @ W
    J[2:, 2:] *= -1
    J = 2 * (J + divided(X @ W - W @ X))
    W, J = U @ W @ U.T, U @ J @ U.T
    check("idempotent second derivative", norm(S @ J + J @ S + 2*W @ W - J), 3.e-12)
    check("commutator second derivative", norm(A @ J - J @ A + 2*(D @ W-W @ D)), 3.e-12)
    b = max(0., 1-32*cost)
    c, cp, cpp = b**4, -128*b**3, 12288*b**2
    dc = tr((I-2*A) @ D)
    ddc = -2*norm(D)**2
    angle = freq*tr(M @ S)
    h = eps * (0.25 + np.sin(angle)/freq)
    H = eps * np.cos(angle)*M
    H2 = -eps * freq * np.sin(angle) * tr(M @ W)**2
    C = cp*h*(I-2*A) + c*U @ divided(U.T @ H @ U) @ U.T
    d2 = (cpp*dc**2 + cp*ddc)*h + 2*cp*dc*tr(H @ W) + c*(H2 + tr(H @ J))
    B = d2 + words(A, D, C)
    local = H2 + words(S, W, H)
    err = max(0., cost)*norm(D)**2 + norm(D)*norm(N)
    check("local remainder / budget", abs(B-c*local)/(eps*err + 2.e-18), 1.e5)
    check("unabsorbed cutoff cost", max(0., c*norm(W)**2 - (1-4*cost)*norm(D)**2), 5.e-13)
    return c*h, C, d2, max(0., cost)*norm(D)**2, c*(local + norm(W)**2/2)


def words(P, Z, C):
    R = C @ Z @ P
    return 2*tr(C @ (np.eye(len(P))-2*P) @ Z @ Z) + 4*tr(R @ R)


def rotate(K, t):
    """Orthogonal Cayley curve with first derivative K and second derivative K^2."""
    eye = np.eye(len(K))
    return np.linalg.solve(eye - t*K/2, eye + t*K/2)


def trial(q, spread, freq):
    n = 4*q
    parts = [slice(4*i, 4*i+4) for i in range(q)]
    P = np.diag(np.tile([1., 1., 0., 0.], q))
    P[2, 2] = 1.
    U = np.zeros_like(P)
    for i in parts:
        U[i, i] = np.linalg.qr(rng.standard_normal((4, 4)))[0]
    A = rng.standard_normal(P.shape)/np.sqrt(n)
    U = rotate(A-A.T, spread) @ U
    P = U @ P @ U.T
    A = rng.standard_normal(P.shape)
    if freq > 10:
        for i in parts:
            A[i, i] *= 10000.
    A = P @ A @ (np.eye(n)-P)
    K = (A-A.T)/norm(A-A.T)
    Z = K @ P-P @ K
    acc = K @ Z-Z @ K
    check("projection acceleration", norm(acc - 2*(np.eye(n)-2*P) @ Z @ Z), 2.e-12)
    C, O = np.zeros_like(P), Z.copy()
    budget = hess = diag = value = keep = 0.
    for i in parts:
        A, D = P[i, i], Z[i, i]
        O[i, i] = 0.
        v, C[i, i], d2, cost, local = block(A, D, freq)
        hess += d2
        value += v
        budget += cost
        diag += words(A, D, C[i, i])
        keep += local
        if tr(A - A @ A) < 1/16 and sum(np.linalg.eigvalsh(A) > 0.5) == 2:
            a, U = np.linalg.eigh(A)
            X = U.T @ D @ U
            X[:2, 2:] = 0
            X[2:, :2] = 0
            R = P[i, :].copy()
            R[:, i] = 0
            check("normal excess", max(0., norm(X)-3*norm(R)*norm(O[i, :])), 2.e-13)
    budget += norm(O)**2
    full = words(P, Z, C)
    c = norm(C, 2)
    check("trace remainder / budget", abs(full - diag)/((c+c*c)*budget + 1.e-18), 40.)
    Q = norm(Z)**2/2 + hess + full
    check("absorption deficit", max(0., 0.25*budget + keep - Q), 2.e-12)
    if freq <= 10:
        assert Q > 0.
    # Independent differences on the Grassmannian, without differentiating eigenspaces.
    def evaluate(t):
        R = rotate(K, t)
        Pt = R @ P @ R.T
        total = 0.
        for i in parts:
            A = Pt[i, i]
            d = tr(A-A @ A)
            a, U = np.linalg.eigh(A)
            if d < 1/32 and sum(a > 0.5) == 2:
                s = tr(U[:, 2:].T @ M @ U[:, 2:])
                total += max(0., 1-32*d)**4 * eps * (0.25 + np.sin(freq*s)/freq)
        return total

    t = 0.00015 if freq <= 10 else 1.e-7
    right, left = evaluate(t), evaluate(-t)
    check("central gradient error", abs((right-left)/(2*t)-tr(C @ Z)), 1.e-8)
    if freq <= 10:
        check("central Hessian error", abs((right+left-2*value)/t**2-hess-tr(C @ acc)), 1.e-7)


def mixture():
    # Use the actual negative endpoint. This algebra does not certify the scale
    # is small enough for the extension lemma.
    for k in (8, 25, 100):
        t = F(1, 10**k)
        v, a, delta = t**3, t**6, t**10
        u = (a+t**4)*v+v**3
        g = 1+delta*t*t+u*v-(a+t**4)*v*v/2-v**4/4
        z = (2*delta*t*t+(a-t**4)*v**2+v**4)/(2*g)
        assert z < 0
        ratio = -2*z/(1-2*z)
        m, q = ratio.numerator, ratio.denominator
        assert F(m, 2*q) + (1-ratio)*z == 0
        assert ratio + (1-ratio)*(1-z) == 1+F(m, 2*q)


if __name__ == "__main__":
    mixture()
    count = 0
    for blocks in (1, 2, 4, 8, 16):
        for tilt in (0., 1.e-5, .012, .041, .065, .085, .12, .5):
            for frequency in (1., 7., 1.e4):
                trial(blocks, tilt, frequency)
                count += 1
    print("Exact cancellations passed. Synthetic trials", count)
    for key in sorted(worst):
        print(f"{key:35} {worst[key]:.5g}")
