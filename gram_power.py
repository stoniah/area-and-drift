"""Gram matrix vs direct frame differentials for gram-power.md.
Numerical stress tests, including zeros, duplicate rows and opposite signs.
"""
import numpy as np
from angular import left, minors, balance


def gram(x, p):
    b = p/2
    r = np.linalg.norm(x, axis=1)
    a = x/np.where(r > 0, r, 1)[:, None]
    c = a @ a.T
    z = abs(minors(a, a))
    w = r**p
    delta = z**(p-2)+(b-1)*c*c-b/2
    kernel = (1-z**(p-2))*c
    g = (r[:, None]*r[None, :])**(p-1)*kernel
    g += np.diag(r**(p-2)*(delta @ w))
    transformed = (r[:, None]*r[None, :])**b*c*abs(c)
    assert np.linalg.eigvalsh(g)[0] > -1e-10
    assert np.linalg.norm(left(x, p)-2*x.T @ g) < 1e-9
    assert np.linalg.norm(2*x.T @ g @ x-np.eye(2)) < 1e-9
    return g, transformed


def check(x, y, p):
    g, j = gram(x, p)
    h, k = gram(y, p)
    m = np.trace(y.T @ g @ y)
    n = np.trace(x.T @ h @ x)
    a = left(x, p) @ y
    b = left(y, p) @ x
    assert max(m, n) < 1+1e-9
    assert (a*a).sum() <= 2*m+1e-9 and (b*b).sum() <= 2*n+1e-9
    gap = 2-np.trace(a @ b)
    assert gap >= 2-m-n-1e-9
    alpha = (p/2)*(p/2-1)/2
    assert 2-m-n >= .5*alpha*np.linalg.norm(j-k)**2-1e-9
    # Align to make the first transition positive semidefinite.
    u, _, v = np.linalg.svd(a)
    rotation = v.T @ u.T
    d = np.eye(2)-a @ rotation
    e = np.eye(2)-rotation.T @ b
    assert gap >= np.trace(d+e)-.25*np.linalg.norm(d+e)**2-1e-9
    return gap


def examples():
    rng = np.random.default_rng(202612311)
    count = 0
    for p in (2.00001, 2.01, 2.3, 2.5, 3., 3.7, 3.99999, 4.):
        for size in (3, 4, 5, 6, 12, 31):
            for i in range(32):
                x = rng.normal(size=(size, 2))
                y = rng.normal(size=(size, 2))
                if i % 4 == 1:
                    x[-1] = -x[0]
                    y[-1] = 0
                elif i % 4 == 2:
                    x[::2, 0] = 0
                    x[1::2, 1] = 0
                    y = x+10**(-i/6)*y
                elif i % 4 == 3:
                    y = x*rng.choice([-1., 1.], size=(size, 1))
                if i >= 16:
                    x *= np.exp(rng.uniform(-2, 2, size=(size, 1)))
                check(balance(x,p), balance(y,p), p)
                count += 1
    print("Pairs checked", count)


def continuum():
    # A finite quadrature of measurements of noncoordinate frames.
    rng = np.random.default_rng(346133)
    A = rng.normal(size=(71, 5))
    count = 0
    for p in (2.1, 2.75, 3.3, 4.):
        for j in range(12):
            B, C = rng.normal(size=(2, 5, 2))
            x, y = balance(A @ B, p), balance(A @ C, p)
            U = np.linalg.lstsq(A,x,rcond=None)[0]
            V = np.linalg.lstsq(A,y,rcond=None)[0]
            first = U @ left(x,p) @ A
            second = V @ left(y,p) @ A
            assert np.linalg.norm(first @ first-first) < 1e-11
            gap = check(x, y, p)
            assert abs(2-np.trace(first @ second)-gap) < 1e-11
            count += 1
    print("Pullbacks checked", count)


def complement():
    import itertools
    rng = np.random.default_rng(32601)
    count = 0
    for p in (2.01, 2.6, 3., 3.9, 4.):
        for n in (5, 6, 7):
            x = np.linalg.qr(rng.normal(size=(n,n)))[0]
            B, C = x[:, :2], x[:, 2:]
            total = 0.
            L = np.zeros_like(C.T)
            # Directly differentiate each complementary maximal minor.
            for ids in itertools.combinations(range(n), n-2):
                block = C[list(ids)]
                power = abs(np.linalg.det(block))**p
                total += power
                L[:, list(ids)] += power*np.linalg.inv(block)
            P = B @ left(B,p)
            assert np.linalg.norm(C @ L/total-(np.eye(n)-P.T)) < 1e-11
            count += 1
    print("Complement checks", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    examples()
    continuum()
    complement()
