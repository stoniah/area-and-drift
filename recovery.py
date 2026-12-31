"""Direct first variations in dimension four. Run with assertions enabled."""
from random import Random
import mpmath as mp
import numpy as np
from scipy.optimize import brentq
from angular import left

if not __debug__:
    raise RuntimeError("Enable assertions")

mp.mp.dps = 95
p0 = mp.findroot(lambda x: 2*x-1-2**(1-x/2), 1.17)


def response(x, p):
    # Differentiate each minor using its two rows.
    g = mp.zeros(4, 2)
    m = 0
    for i in range(4):
        for j in range(i+1, 4):
            t = x[i, 0]*x[j, 1]-x[i, 1]*x[j, 0]
            m += abs(t)**p
            a = mp.sign(t)*abs(t)**(p-1)
            g[i, 0] += a*x[j, 1]
            g[i, 1] -= a*x[j, 0]
            g[j, 0] -= a*x[i, 1]
            g[j, 1] += a*x[i, 0]
    z = x*g.T/m
    assert mp.norm(z*z-z) < mp.mpf("1e-74")
    return z


def had(r):
    a = mp.exp(r/2)
    b = 1/(a*mp.sqrt(2))
    return mp.matrix([[a, 0], [0, a], [b, -b], [b, b]])


def charts(p):
    for k in (3, 5, 9):
        r = mp.mpf(10)**(-k)
        x, y = [response(had(t), p) for t in (r, -r)]
        val = mp.svd((x+y)/2, compute_uv=False)[2]
        c = 2**(1-p/2)
        g = (mp.cosh((p-1)*r)+c*mp.cosh(r))/(mp.cosh(p*r)+c)
        assert abs(val-abs(1-g)/2) < mp.mpf("1e-87")
        if p >= p0:
            assert val > 0
    print("p", mp.nstr(p, 11), "third singular value at 1e-9", mp.nstr(val, 8))


def folds():
    for q in (1.001, 1.10, 1.15, float(p0)-1e-6):
        p = mp.mpf(q)
        c = 2**(1-p/2)
        def eq(r):
            return mp.sinh((2*p-1)*r/2)/mp.sinh(r/2)-c
        t = brentq(lambda a: float(eq(a)), 1e-8, 1000)
        r = mp.findroot(eq, t, tol=mp.mpf("1e-76"))
        x, y, z = [response(had(v), p) for v in (r, -r, 0)]
        assert mp.norm((x+y)/2-z) < mp.mpf("1e-73")
        assert mp.norm(x*y-x)+mp.norm(y*x-y) < mp.mpf("1e-73")
        assert mp.norm(x-y) > mp.mpf("1e-5")
    print("Four lower collisions passed.")


def high():
    for q, h in (("4.25", 16), ("5", 5), ("8", 3), ("12", 3)):
        p, x = mp.mpf(q), mp.mpf(10)**(-h)
        a, b, y = p-1, p/2, 1-x
        rhs = (1-y**a)*x**(1-b)

        def eq(r):
            return ((2*(1+y**b)*mp.sinh(a*r)+x**b*mp.sinh((2*p-1)*r))
                    /mp.sinh(r)/rhs-1)

        t = brentq(lambda r: float(eq(r)), 1e-8, 20)
        r = mp.findroot(eq, t, tol=mp.mpf("1e-73"))

        def chart(t):
            d = mp.sqrt(x)*mp.exp(t)
            v = mp.sqrt(y)
            return mp.matrix([[1, 0], [0, d], [1/d, v], [v/d, 1]])

        u, v = [response(chart(t), p) for t in (r, -r)]
        assert mp.norm(u-v) > mp.mpf("1e-14")
        assert mp.norm(u*v-u)+mp.norm(v*u-v) < mp.mpf("1e-60")
    print("Four upper collisions passed.")


def adversarial():
    rng = Random(260731)
    cnt = 0
    minimum = mp.inf
    for p in (p0, p0+mp.mpf("1e-17"), mp.mpf("1.32"), mp.mpf("1.4"), mp.mpf(4)):
        for j in range(70):
            # Two independent frame columns in a chart. Force a sign
            # change at a small minor or cross a determinant-zero locus.
            a, b, c = [mp.mpf(rng.choice([-1, 1]))*mp.mpf(10)**rng.randint(-5, 2)
                       for _ in range(3)]
            d = b*c/a
            r = mp.mpf(10)**(-rng.randint(2, 10))
            if j % 2:
                def chart(t):
                    return mp.matrix([[1, 0], [0, 1], [t, b], [c, a+t]])
            else:
                def chart(t):
                    return mp.matrix([[1, 0], [0, 1], [a, b], [c, d+t]])
            x, y = [response(chart(t), p) for t in (r, -r)]
            gap = 2-sum((x*y)[i, i] for i in range(4))
            assert gap > 0
            minimum = min(gap, minimum)
            cnt += 1
    print("Opposite signs", cnt, "smallest positive gap", mp.nstr(minimum, 6))


def noisy():
    rng = np.random.default_rng(20261230)
    for p in [float(p0), 1.18, 1.4, 2., 2.5, 4.]:
        for t in [1., .01, .0001]:
            x = rng.normal(size=(4, 2))
            y = x+t*rng.normal(size=(30, 4, 2))
            weights = rng.dirichlet(np.ones(len(y)))
            ps = [v@left(v, p) for v in y]
            m = np.einsum("i,ijk->jk", weights, ps)
            e = t**2*rng.normal(size=(4, 4))
            u, s, _ = np.linalg.svd(m+e)
            z = u[:, :2]
            pt = z@left(z, p)
            avg = sum(w*(2-np.trace(pt@q)) for w, q in zip(weights, ps))
            assert abs(avg-np.trace((np.eye(4)-pt)@m)) < 1e-11
            assert -1e-11 < avg <= 4*np.linalg.norm(np.eye(4)-pt, 2)*(
                s[2]+np.linalg.norm(e, 2))+1e-11
    print("Noisy SVD identities passed.")


if __name__ == "__main__":
    for power in (p0, p0+mp.mpf("1e-10"), mp.mpf("1.5"), mp.mpf(2)):
        charts(power)
    folds()
    high()
    adversarial()
    noisy()
