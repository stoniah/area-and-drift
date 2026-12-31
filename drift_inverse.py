"""Diagnostic for the two phase equations and their curvature identity.
The input is the smoothed finite-grid proxy in drift_modes.py.
"""
from pathlib import Path
import gzip

import numpy as np
from scipy.linalg import solve
from scipy.optimize import brentq
from drift_modes import law


def proxy(m, cutoff=128, step=1/16):
    t, b = law()
    u = np.linspace(0, t[-1], m+1)
    f = np.interp(u, t, b)
    w = np.full(m+1, u[1]/(2*np.pi))
    w[[0, -1]] *= .5
    f /= w @ f
    p = f.copy()
    K = np.zeros((m+1, m+1))
    for j in range(m):
        k = m+1-j
        wt = w[:k].copy()
        wt[-1] = w[-1]
        p[j] -= (wt*f[:k]) @ f[j:]
        K[j, j:] += wt*f[:k]
        K[j, :k] -= wt*f[j:]

    def mode(a, b):
        root = brentq(lambda x: 2*((p*w) @ np.cos(x*u)), a, b)
        q = np.array([u[1]*np.trapezoid(p[j:]*np.cos(root*u[:m+1-j]))
                      for j in range(m+1)])
        assert abs(q[0]) < 1e-10
        q[0] = 0
        return root, q

    roots, q = zip(mode(3.75, 3.91), mode(6.6, 7))
    h = solve(np.eye(m+1)-K, np.array(q).T)
    j = np.arange(1, cutoff+1)
    A = np.exp(-1j*np.outer(j, u))
    rhat = (1j*j[:, None]) * (A @ (w[:, None]*h))
    u1 = (1-A[0] @ (w*f)).real
    with gzip.open(Path(__file__).with_name("drift-witness.txt.gz"), "rt") as fp:
        next(fp)
        a = 2*np.array([np.linalg.norm(list(map(float, next(fp).split()[1:])))
                        for _ in j])/1e20
    dual = (rhat.conj().T @ (a[:, None]*rhat)).real

    # Composite midpoint rule. Frequencies avoid 1 and the two removable poles.
    s = np.arange(step/2, cutoff, step)
    Z = 1-np.concatenate([np.exp(-1j*np.outer(v, u)) @ (w*f)
                          for v in np.array_split(s, 16)])
    D = (s**2*(1-abs(Z)**2)/abs(Z)**2)[:, None]/(
        s[:, None]**2-np.square(roots))
    J = step/(np.pi*(s**2-1))
    grad = J @ D
    curvature = u1*((D*J[:, None]).T @ D)
    error = np.linalg.norm(curvature-dual)/np.linalg.norm(dual)
    print("steps", m, "cutoff", cutoff, "max phase slope", "%.4g" % max(abs(grad)),
          "max first moment derivative", "%.4g" % max(abs(rhat[0])),
          "relative curvature difference", "%.4g" % error)
    print("eigenvalues", np.linalg.eigvalsh(curvature), np.linalg.eigvalsh(dual))
    assert np.linalg.eigvalsh(curvature)[0] > 0
    return error


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for size in (256, 512, 1024):
        proxy(size)
    proxy(1024, 192, 1/32)
