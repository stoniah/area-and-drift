"""Arithmetic and independent finite-frame tests for angular.md."""
import numpy as np
from scipy.optimize import least_squares
from scipy.special import beta
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions")


def arithmetic():
    p, s = sp.symbols("p s")
    a = p-1
    c = [sp.Integer(1)]
    for j in range(6):
        c.append(c[-1]*(2*j-p)/(2*j+p+2))
    g = c[4]*(1-64/p)
    A = a*(1+(1+c[4])*s/2+c[4]*s**2/2)+p*c[2]*(1+s/2)**2+p*c[6]*s**2/4
    H = 1-(1+g)*s/2+g*s**2/2+16/p*c[2]*(1-s/2)**2+144/p*c[6]*s**2/4
    C = -4*a*c[4]*s/p-4*c[2]*(1-s**2/4)-12*c[6]*s**2/4
    D = sp.factor((A*H-C**2).subs(s, 0))
    cubic = 2*p**3+19*p**2-46*p+24
    assert sp.cancel(D-cubic/((p+2)*(p+4))) == 0
    assert cubic.subs(p, sp.Rational(1241190, 10**6)) < 0
    assert cubic.subs(p, sp.Rational(1241191, 10**6)) > 0
    b = -sp.Rational(17, 22)
    Q = (A+2*b*C+b**2*H).subs(s, -sp.Rational(1, 40))
    coeff = [-108394502517, 349211945144, 378721320399, 145248532312,
             27628603137, 2804213416, 145314981, 3021128]
    num = sum(x*a**j for j, x in enumerate(coeff))
    den = 1548800*sp.prod(p+2*j for j in range(1, 7))
    assert sp.cancel(Q-num/den) == 0
    assert all(x > 0 for x in coeff[1:])
    assert num.subs(p, sp.Rational(1241195, 10**6)) < 0
    print("Both polynomial identities and rational endpoint signs passed.")
    return sp.lambdify(p, num/den, "numpy")


def wedge(x, y):
    return x[..., 0]*y[..., 1]-x[..., 1]*y[..., 0]


def minors(x, y):
    return wedge(x[:, None], y[None, :])


def left(x, p):
    d = minors(x, x)
    return 2*((np.sign(d)*abs(d)**(p-1)) @
              np.column_stack((x[:, 1], -x[:, 0]))).T/(abs(d)**p).sum()


def balance(x, p):
    def transform(v):
        return x @ np.array([[np.exp(v[0]), v[1]], [0., np.exp(v[2])]])

    def eq(v):
        u = transform(v)
        w = np.linalg.norm(u, axis=1)**(p-2)
        return (u.T @ (w[:, None]*u)-np.eye(2))[np.triu_indices(2)]

    x = np.linalg.qr(x, mode="reduced")[0]
    v = least_squares(eq, np.zeros(3), gtol=1e-13, xtol=1e-13, ftol=1e-13)
    assert np.linalg.norm(eq(v.x)) < 1e-9
    x = transform(v.x)
    return x/(abs(minors(x, x))**p).sum()**(1/(2*p))


def mixed():
    rng = np.random.default_rng(20261231)
    count = 0
    for p in (2., 2.001, 2.37, 3., 3.91, 4.):
        for n in (4, 7, 17, 43):
            for j in range(16):
                x = rng.normal(size=(n, 2))
                y = rng.normal(size=(n, 2))
                if j % 3 == 0:
                    x[-1] = 0
                if j % 4 == 0:
                    y = x+1e-4*y
                x, y = balance(x, p), balance(y, p)
                assert (abs(minors(x, y))**p).sum() <= 1+2e-10
                l = left(x, p)
                assert np.linalg.norm(l @ x - np.eye(2)) < 1e-11
                u, sv, vh = np.linalg.svd(l@y)
                delta = minors(y @ vh.T @ u.T - x, x)
                assert sv.sum() <= 2+1e-10
                assert 1-sv.prod()+1e-10 >= 2/p*(abs(delta/2)**p).sum()
                count += 1
    print("Mixed energy, nuclear and determinant checks", count)


def polygon(phi, p):
    u = np.stack((np.cos(phi), np.sin(phi)), axis=-1)
    w = 1-np.cos(8*phi)/40
    x = u*w[..., None]**(1/p)
    y = (np.cos(4*phi)[..., None]*x
         -17/22*np.sin(4*phi)[..., None]*np.stack((-x[..., 1], x[..., 0]), axis=-1))
    return x, y


def variation(x, y, z, v, p):
    d = wedge(x, z)
    assert np.all(abs(d) > 0)
    e = wedge(y, z)+wedge(x, v)
    return (p-1)*abs(d)**(p-2)*e**2+2*np.sign(d)*abs(d)**(p-1)*wedge(y, v)


def circle(n, p):
    # For each separation the determinant of base rows has sine factor
    # independent of the starting angle. After extracting it, the weighted
    # expression is a trigonometric polynomial of degree at most 24 in
    # that angle. For n divisible by 32 a 32-point average is exact.
    assert n % 32 == 0
    t = np.pi*np.arange(32)/32
    x, y = polygon(t[:, None], p)
    out = 0.
    for j in range(1, n, 2048):
        d = np.pi*np.arange(j, min(n, j+2048))/n
        z, v = polygon(t[:, None]+d[None, :], p)
        out += variation(x, y, z, v, p).sum()
    mu = beta((1+p)/2, .5)/np.pi
    q = out/(n*32*mu)
    if n <= 256:
        x, y = polygon(np.arange(n)*np.pi/n, p)
        assert np.linalg.norm(left(x, p)@y) < 1e-12
        i, j = np.triu_indices(n, 1)
        full = variation(x[i], y[i], x[j], y[j], p).sum()*2/(n*n*mu)
        assert abs(full-q) < 1e-12
        if q < -1e-3:
            ratio = (abs(minors(x+.001*y, x+.001*y))**p).sum()/(abs(minors(x, x))**p).sum()
            assert ratio < 1
    return q


if __name__ == "__main__":
    limit = arithmetic()
    mixed()
    for power in (1.001, 1.2, 1.24, 1.241195):
        values = [circle(n, power) for n in (32, 256, 4096, 32768)]
        print(f"p={power:.6f}  finite", *(f"{v:.9g}" for v in values),
              f" limit={limit(power):.9g}")
        assert values[-1] < 0 and abs(values[-1]-limit(power)) < 2e-7
