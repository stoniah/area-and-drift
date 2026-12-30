"""Reproduce the two-jump and finite network tests. No input files."""
from math import cos, gcd, pi, sin, sqrt
from itertools import combinations

import numpy as np
from scipy.optimize import brentq


def params(r):
    s = brentq(lambda t: sin(t) - r*sin(r*t), pi/2, pi, xtol=2e-15)
    return s, 1/(cos(r*s)-cos(s))


def jumps(r, t):
    return 1-((1+r)*np.exp(-1j*(1-r)*t)+(1-r)*np.exp(-1j*(1+r)*t))/2


def check_cycle(n, positive, s, mass):
    r = 1/n
    a = np.zeros((n, n))
    phases = [0.]
    for i in range(n):
        k = (i+1) % n
        if i in positive:
            a[i, k] = 1
            phases.append(phases[-1]+1-r)
        else:
            a[k, i] = 1
            phases.append(phases[-1]-1-r)
    assert abs(phases.pop()) < 2e-13
    b = mass*(np.eye(n)-a)
    assert np.linalg.norm(b, 2) > 1+1e-5
    assert np.linalg.eigvalsh(b+b.T)[0] > -1e-13
    errors = []
    for t in np.r_[np.linspace(0, pi, 13), pi-s]:
        q = np.exp(1j*t)*b
        support = np.linalg.eigvalsh((q+q.T.conj())/2)[-1]
        errors.append(abs(support-mass*(cos(t)+cos((pi-t)/n))))
        assert support <= 1+1e-13
    for j in [2, 3, 10, 137]:
        c = s/j
        v = np.exp(-1j*c*np.array(phases))/sqrt(n)
        y = np.vdot(v, b @ v)
        errors.append(abs(y-mass*jumps(r, c)))
        errors.append(abs(sin(c)*y.imag-cos(c)*y.real-mass*(cos(c*r)-cos(c))))
        w = -np.exp(-1j*s)
        q = np.conj(w)*b
        u = np.exp(-1j*s*np.array(phases))/sqrt(n)
        errors.append(np.linalg.norm((q+q.T.conj()) @ u/2 - u))
    return max(errors)


def run():
    rng = np.random.default_rng(5151)
    count = 0
    worst = 0.
    print("N  cap   efficiency   x_min/y^2 limit")
    for n in range(3, 34, 2):
        r = 1/n
        s, mass = params(r)
        if n == 3:
            assert abs(mass-3*sqrt(3)/8) < 1e-14
        C = mass*(1-r*r)
        print(f"{n:2d} {mass:.10f} {C:.10f} {1/(2*C):.10f}")
        t = np.r_[np.linspace(-pi*n, pi*n, 30001), s, n*pi-s]
        assert abs(np.abs(mass*jumps(r, t)).max()-1) < 2e-14
        for j in [2, 3, 6, 12, 31, 101]:
            c = s/j
            lam = sin(c*r)/(j*sin(s*r))
            theta = np.r_[np.linspace(-pi, pi, 8193), c*(1+r), c*(1-r)]
            g = np.cos(theta-c)-cos(c)-lam*(np.cos(j*theta-s)-cos(s))
            target = cos(c*r)-cos(c)-lam/mass
            assert 0 < target and abs(g.max()-target) < 1e-14
        orders = (combinations(range(n), (n+1)//2) if n <= 9 else
                  [rng.choice(n, (n+1)//2, replace=False) for _ in range(4)])
        for positive in orders:
            worst = max(worst, check_cycle(n, positive, s, mass))
            count += 1
    assert worst < 2e-13
    print(f"{count} cycle orientations, max residual {worst:.3g}")
    fail = []
    for n in range(6, 201):
        for m in range(2, n//3+1):
            if gcd(m, n) != 1:
                continue
            r = m/n
            s, mass = params(r)
            k = n if m*n % 2 == 0 else pow(m, -1, 2*n)
            fail.append(abs(mass*jumps(r, k*pi))-1)
    assert min(fail) > 1e-8
    print(f"{len(fail)} excluded fractions, min disk violation {min(fail):.5g}")
    for r in np.linspace(.001, 1/3, 173):
        s, mass = params(r)
        lam = 2*r/(s*sin(s*r))
        x = np.r_[np.linspace(-1, 3, 4097), 1-r, 1+r]
        score = 2*x-x*x-lam*(np.cos(s*(x-1))-cos(s))
        target = 1-r*r-lam/mass
        assert target > 0 and abs(score.max()-target) < 2e-14
    print("173 real-line dual checks passed")


if __name__ == "__main__":
    run()
