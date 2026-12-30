"""Cross-check the four-dimensional projection window in paired coordinates.

Run with Python 3, mpmath 1.3.0 and numpy 2.2.5. Uses only synthetic inputs.
"""
import mpmath as mp
import numpy as np


def pair_swap(v):
    return [v[i ^ 1] for i in range(6)]


def dot(x, y):
    return mp.fsum(a*b for a, b in zip(x, y))


def roots():
    mp.mp.dps = 65
    new = mp.findroot(lambda x: 2**(1-x/2)-(2*x-1), (1, 1.5))
    old = mp.findroot(lambda x: (3-2*x)*2**(1-x/2)-1, (1, 1.5))
    print("new and old lower thresholds", mp.nstr(new, 17), mp.nstr(old, 17))
    assert old < mp.mpf("1.15") < new


def violation(p, x, small, step):
    p, x, v = map(mp.mpf, [p, x, step])
    u = [mp.sqrt(x)]*2 + [mp.sqrt(1-x)]*2 + [mp.mpf(1), mp.mpf(-1)]
    w = list(u)
    i = 0 if small else 4
    w[i] *= mp.exp(v)
    w[i+1] *= mp.exp(-v)
    for t in (u, w):
        assert abs(dot(t, pair_swap(t))) < mp.eps*8
    g = [mp.sign(t)*abs(t)**(p-1) for t in u]
    D = dot(u, g)
    lam = dot(g, pair_swap(g))/(2*D)
    s = [a-lam*b for a, b in zip(g, pair_swap(u))]
    assert abs(dot(s, pair_swap(s))) < mp.eps*8
    ratio = dot(s, w)/D*(D/mp.fsum(abs(t)**p for t in w))**(1/p)
    assert ratio > 1
    print("p, x, path, relative projection increase", mp.nstr(p, 8),
          mp.nstr(x, 6), mp.nstr(v, 6), mp.nstr(ratio-1, 9))


def random_checks():
    rng = np.random.default_rng(5200)
    i, j = np.array([[0, 1], [2, 3], [0, 2], [3, 1], [0, 3], [1, 2]]).T
    rev = np.arange(6) ^ 1
    def wedge(X):
        return X[:, i, 0]*X[:, j, 1]-X[:, i, 1]*X[:, j, 0]
    def normalize(x, p):
        return x/(abs(x)**p).sum(axis=1, keepdims=True)**(1/p)
    worst = 0.
    for p in (1.16728, 1.18, 1.25, 4/3, 1.5, 1.9, 2., 2.1, 3., 3.9, 4.):
        T, U = [normalize(wedge(rng.normal(size=(5000, 4, 2))), p)
                for _ in range(2)]
        G = np.sign(T)*abs(T)**(p-1)
        lam = (G*G[:, rev]).sum(axis=1, keepdims=True)/2
        S = G-lam*T[:, rev]
        assert abs((S*S[:, rev]).sum(axis=1)).max() < 3e-14
        assert np.all(abs(lam) < min(1., p-1)*abs(T*T[:, rev])**((p-2)/2))
        worst = max(worst, abs((S*U).sum(axis=1)).max())
    assert worst < 1
    print("55000 random comparisons, largest ratio", worst)


if __name__ == "__main__":
    roots()
    for p in ("1.15", "1.16727"):
        violation(p, "0.5", False, "0.0001")
    for p, x in [("4.1", "1e-16"), ("4.5", ".0001"), ("5", ".01"), ("8", ".01")]:
        violation(p, x, True, ".001")
    random_checks()
