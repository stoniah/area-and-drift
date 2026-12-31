"""Diagnostics of the negative rank-one formula. No certified error bounds."""
import math
import numpy as np


def lowest(diagonal, weights, d):
    # Smallest eigenvalue of diag(y)-d vv^T, with weights = v^2.
    # Work in distances from the first pole to avoid cancellation.
    gap = diagonal - diagonal[:, :1]
    lo = np.zeros(len(weights))
    hi = d * weights.sum(axis=1)
    if d == 0:
        return diagonal[:, 0]
    for _ in range(46):
        mid = (lo + hi) / 2
        positive = d * (weights / (gap + mid[:, None])).sum(axis=1) > 1
        lo = np.where(positive, mid, lo)
        hi = np.where(positive, hi, mid)
    return diagonal[:, 0] - (lo + hi) / 2


def root_mean(y, weights):
    lo, hi = 0., 2.
    assert lowest(y, weights, lo).mean() > 0 > lowest(y, weights, hi).mean()
    for _ in range(17):
        mid = (lo + hi) / 2
        if lowest(y, weights, mid).mean() > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def batch(rng, k, n):
    # Orthonormal frame. Keep the two marked coordinate rows for
    # directly checking both signs of the original tilt.
    X = rng.normal(size=(n, 2*k, k))
    frame = np.linalg.qr(X)[0]
    top = frame[:, :k]
    U = top.transpose(0, 2, 1) @ top
    vals, V = np.linalg.eigh(U)
    y = vals*k**2
    v = np.sqrt(k) * np.einsum("ni,nij->nj", frame[:, k], V)
    u = np.sqrt(k) * np.einsum("ni,nij->nj", frame[:, 0], V)
    g = rng.normal(size=(n, k))
    want = k * np.linalg.svd(X[:, :k], compute_uv=False)[:, ::-1]**2
    probe = .4
    low = lowest(y, v*v, probe)
    rank1 = (np.eye(k) * y[:, None, :] - probe*v[:, :, None]*v[:, None, :])
    full = rank1 + probe*u[:, :, None]*u[:, None, :]
    direct = np.linalg.eigvalsh(rank1)[:, 0]
    true = np.linalg.eigvalsh(full)[:, 0]
    assert np.max(abs(low-direct)) < 1.e-8 and np.min(true-low) > -1.e-8
    # Equal tilt, exact mean formula tested on the same random plane.
    equal = (1+2*probe/k**2)*y[:, 0]-probe
    return y, v*v, want, g*g, np.stack((low, true, equal), axis=1)


def run():
    rng = np.random.default_rng(814601)
    M = 2*(1-math.sqrt(math.pi/2)*math.exp(.5)*math.erfc(1/math.sqrt(2)))
    print("M and dispersed radius factor", round(M, 6), round(2*math.sqrt(M), 6))
    for k in (4, 8, 16, 32, 64):
        batches = [batch(rng, k, 100) for _ in range(40)]
        y, weights, w, normals, values = (np.concatenate(parts) for parts in zip(*batches))
        plane = root_mean(y, weights)
        gaussian = root_mean(w, normals)
        print("k", k, "sample roots (plane, Wishart)", round(plane, 4), round(gaussian, 4))
        print("  implied factors", round(2*np.sqrt(plane), 4), round(2*np.sqrt(gaussian), 4))
        print("  means at d=.4 (negative block, both blocks, equal)", values.mean(axis=0).round(5))
        print("  Monte Carlo SEs", (values.std(axis=0, ddof=1)/np.sqrt(len(values))).round(5))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    run()
