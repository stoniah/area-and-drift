"""Direct tests of the reweighted two-jump inequality and global parabola."""
import mpmath as mp
import numpy as np


def comparison(n):
    k = (n-1)//2
    l = k+1
    A = mp.mpf(l)/n
    s = mp.findroot(lambda x: mp.sin(x)-mp.sin(x/n)/n, mp.pi)
    eta = mp.pi-s
    D = mp.cos(s/n)-mp.cos(s)
    a0 = [mp.mpf(j)/103 for j in range(1, 103)]
    a0 += [mp.mpf("1e-14"), 1-mp.mpf("1e-14"), A-mp.mpf("1e-12"), A+mp.mpf("1e-12")]
    result = []
    for a in a0:
        b = 1-a
        q = n*n/(l*l/a+k*k/b)
        X, Y = q*A/a, q*(1-A)/b
        W = (mp.pi-q*eta)/n
        t = (mp.pi-q*eta-W*X)/k
        z = 1-a*mp.exp(-1j*k*t)-b*mp.exp(-1j*l*t)
        actual = mp.re(z*mp.exp(-1j*q*eta))
        lower = 2-q*(2-D)
        assert actual > lower
        result.append((actual-lower)*n**4/(q*(1-q)))
    return result


def scalar_bounds():
    # Direct trigonometric tests, including noncontact angles
    # and both sides of the negative support bound.
    worst = float("inf")
    for h in np.linspace(.015, np.sqrt(5/3), 201):
        u = np.linspace(-np.pi/h, np.pi/h, 20001)
        F = 2*np.sin(h*u)/h - 4*(np.sin(h*u/2)/h)**2
        ok = F >= -.5
        assert u[ok].min() >= -.25
        assert u[ok].max() <= (2. if h > 1 else 2.25)
        diff = (2*u-u*u-F)/h**2-u*u/9+1/80
        worst = min(worst, diff[ok].min())
    assert worst > 0
    print("minimum sampled Taylor slack", worst)


def deletion():
    rng = np.random.default_rng(5201)
    count = 0
    for _ in range(200):
        p = rng.random(18)
        p *= rng.uniform(.5, 1)/p.sum()
        v = (1-np.exp(1j*rng.uniform(-np.pi, np.pi, (500, len(p)))))*p
        z = v.sum(axis=1)
        keep = (abs(z) <= 1)
        rem = abs(v[keep, :-3].sum(axis=1))
        assert np.all(rem <= 1+p[-3:].sum()/2)
        count += keep.sum()
    print("feasible sampled deletions", count)


if __name__ == "__main__":
    mp.mp.dps = 65
    all_values = []
    for n in list(range(3, 32, 2)) + [61, 101, 501]:
        all_values.extend(comparison(n))
    print("weights tested", len(all_values), "smallest scaled slack",
          mp.nstr(min(all_values), 12))
    scalar_bounds()
    deletion()
