"""Numerical checks of the circle problem by independent finite LPs.

Uses NumPy and SciPy. A grid optimizer tests the exact formulas only
at the sampled parameters. It is not a proof over all measures.
"""
from math import gcd
import numpy as np
from scipy.optimize import linprog


def formula(n, k):
    assert 2*k <= n and gcd(n, k) == 1
    j = np.arange(n)
    r = np.arange(1, k)*n//k
    x = np.cos(2*np.pi*r/n)
    s = np.prod((np.cos(2*np.pi*j[:, None]/n)-x)/(1-x), axis=1)
    t = s.sum()
    law = np.zeros(n)
    law[j*k % n] = s/t
    h = np.fft.fft(s).real/n
    zero = np.minimum(j*k % n, (-j*k) % n) >= k
    far = np.minimum(j, n-j) >= k
    assert min(s) > -2e-10 and min(h) > -2e-10
    assert np.abs(s[~zero & (j != 0)]).max(initial=0) < 1e-8
    assert np.min(s[zero]) > 1e-10
    assert np.max(np.abs(h[far])) < 2e-10
    assert abs(t*h.sum()-t) < 2e-9
    assert np.max(np.abs(np.fft.fft(law)-n*h[j*k % n]/t)) < 2e-9
    # Second test using the circular graph SDP reduced by translations.
    # Its variables are the entries of the PSD circulant, diagonal fixed to 1.
    score = law @ np.sin(np.pi*j/n)
    return t, score, law


def graph_lp(n, k):
    arcs = np.arange(k, n//2+1)
    A = -np.cos(np.outer(2*np.pi*np.arange(1, n//2+1)/n, arcs))
    result = linprog(-np.ones(len(arcs)), A, np.ones(len(A)))
    assert result.success
    return 1-result.fun, np.sin(np.pi*arcs/n) @ result.x/(1-result.fun)


def chord_lp(N, t):
    x = np.arange(N//2+1)*2*np.pi/N
    A = -np.cos(np.outer(np.arange(1, N//2+1), x))
    res = linprog(-np.sin(x/2)/t, A, np.ones(len(A)), np.ones((1, len(x))), [t-1],
                  options={"dual_feasibility_tolerance": 1.e-10,
                           "primal_feasibility_tolerance": 1.e-10})
    assert res.success
    return -res.fun


def test(n, k):
    t, score, law = formula(n, k)
    t0, score0 = graph_lp(n, k)
    assert abs(t-t0) < 2e-8 and abs(score-score0) < 2e-8
    diff = abs(chord_lp(24*n, t)-score)
    assert diff < 2e-8
    lift = np.pad(law, (0, n))
    values = 1-np.fft.fft(lift)
    odd = abs(values[1::2])
    assert abs(max(odd)-np.hypot(1-1/t, score)) < 1.e-9
    assert max(abs(values[::2])) < 1+1.e-9
    assert abs(max(values.imag)-score) < 1.e-9
    return t, score, max(odd), diff


def explore():
    # Exploratory non-breakpoint LPs. The support and all harmonics on
    # each finite cyclic group are included.
    for N in [60, 120, 240, 480, 840]:
        print("grid", N, [round(chord_lp(N, t), 9) for t in (2.1, 2.4, 2.5, 2.7, 3.2)])


if __name__ == "__main__":
    results = []
    for n in range(2, 19):
        for k in range(1, n//2+1):
            if gcd(n, k) != 1:
                continue
            t, score, odd, diff = test(n, k)
            results.append((k/n, t, score, odd, diff))
            if (n, k) in [(7, 2), (8, 3), (11, 4), (13, 5), (4, 1), (5, 1)]:
                print(f"{k}/{n} t={t:.10f} chord={score:.10f} max odd={odd:.10f}")
    results.sort()
    assert np.all(np.diff(np.array(results)[:, 1:4], axis=0) < 0)
    print("rational cases", len(results), "max grid discrepancy", max(x[-1] for x in results))
    explore()
