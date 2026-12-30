"""Adversarial checks of the four-dimensional SAC argument, NumPy 2.2.5."""
from itertools import combinations
import numpy as np


def data(X, p):
    a, b = X.transpose(2, 0, 1)
    T = a[:, :, None]*b[:, None, :] - b[:, :, None]*a[:, None, :]
    H = np.sign(T)*abs(T)**(p-1)
    w = (T*H).sum((1, 2))/2
    P = -(T @ H)/w[:, None, None]
    t = T[:, [0, 2, 0, 3, 0, 1], [1, 3, 2, 1, 3, 2]] / w[:, None]**(1/p)
    # Independent first derivative from cofactors of all two-row minors.
    U = np.zeros_like(X)
    for i, j in combinations(range(4), 2):
        rot_j = np.stack((b[:, j], -a[:, j]), axis=1)
        rot_i = np.stack((b[:, i], -a[:, i]), axis=1)
        U[:, i] += H[:, i, j, None]*rot_j
        U[:, j] -= H[:, i, j, None]*rot_i
    alt = (X @ U.transpose(0, 2, 1))/w[:, None, None]
    assert np.max(abs(P-alt)) < 3e-12
    return t, alt


def dot(x, y):
    return (x*y).sum(1)


def paired(x):
    return x[:, ::2]*x[:, 1::2]


def test(X, Y, p):
    t, P = data(X, p)
    u, R = data(Y, p)
    g = np.sign(t)*abs(t)**(p-1)
    h = np.sign(u)*abs(u)**(p-1)
    orient = np.where(dot(t, h)+dot(g, u) < 0, -1, 1)
    u *= orient[:, None]
    h *= orient[:, None]
    D = dot(t, u[:, np.arange(6) ^ 1])
    Q = dot(g, h[:, np.arange(6) ^ 1])
    gap = 2-np.trace(P @ R, axis1=1, axis2=2)
    assert np.max(abs(gap-1+dot(t, h)*dot(g, u)-D*Q)) < 2e-11
    d = t-u
    L = dot(d, g-h)
    adverse = D*Q < 0
    assert np.max(-D*Q) < 1/3 and np.min(gap) > -2e-11
    if p < 2:
        assert np.all(abs(Q[adverse])/2**(2/p-1) < 0.713)
    if p > 2:
        C = np.divide(g-h, d, out=(p-1)*abs(t)**(p-2), where=d != 0)
        root = np.sqrt(paired(C))
        assert np.max(root) < 2.25
        V = -paired(d)
        first = V*D[:, None] > 0
        for a in [g, h]:
            lhs = -np.sign(D)*paired(a).sum(1)
            assert np.all((lhs[:, None]-(2/3)*root)[first] < 2e-10)
        assert np.max(abs(D-V.sum(1))) < 2e-12
        assert np.max(abs(Q-paired(g).sum(1)-paired(h).sum(1)
                          -(V*root**2).sum(1))) < 2e-11
    print(f"{p:.4f}  {len(t)}  {adverse.sum()}  {(-D*Q).max():.7f}  "
          f"{(gap/L).min():.7f}")


if __name__ == "__main__":
    gen = np.random.default_rng(5353)
    X = gen.normal(size=(24000, 4, 2))
    Y = gen.normal(size=X.shape)
    Y[:12000] = X[:12000] + np.exp(gen.uniform(-5, -0.5, (12000, 1, 1)))*Y[:12000]
    print("p  pairs  adverse  max(-DQ)  min(gap/L)")
    for p in (1.4, 1.41, 1.5, 1.65, 1.9, 2, 2.1, 2.5, 2.9, 3, 3.5, 3.99, 4):
        test(X, Y, p)

if __name__ == "__main__":
    # Graphs in De Rosa, Firester and Tsiamis, Remark 2.
    for p in (4.5, 5, 6, 8, 12):
        r = 0.003
        d = np.sqrt(1-2*r**2)
        X = np.array([[[1., 0.], [0., 1.], [d, r], [-2*r, d]]])
        Y = np.array([[[1., 0.], [0., 1.], [d, 2*r], [-r, d]]])
        t, P = data(X, p)
        u, R = data(Y, p)
        gain = np.linalg.det((P @ Y)[0, :2])-1
        gap = 2-np.trace((P @ R)[0])
        assert gain > 0 and gap < 0
        print(f"DFT pair p={p}, gain={gain:.6g}, gap={gap:.6g}")
