"""Independent finite tests for graph templates and smallest examples.

NumPy is the only dependency. Hermitian sampling is a diagnostic only.
"""
from math import cos, pi, sqrt

import numpy as np


def shift(n, step):
    return np.roll(np.eye(n), step, axis=1)


def sampled_radius(B, count=1024):
    return max(np.linalg.eigvalsh(z*B + z.conjugate()*B.T)[-1]/2
               for z in np.exp(1j*np.linspace(0, pi, count+1)))


def phase_bins(q, split_twice=False):
    """Orient using actual phase differences, independently of flux formulas."""
    assert q >= 3 and q % 2
    alpha = pi*(q-1)/(2*q)
    path_signs = [1]*((q-3)//2) + [-1]*((q-1)//2)
    signs = np.cumprod([1]+path_signs+[1])
    rows = []
    for j in range(q):
        if split_twice and j in [q-2, q-1]:
            rows.extend([(j, 1, .5), (j, -1, .5)])
        elif j == q-1:
            rows.extend([(j, signs[j], .75), (j, -signs[j], .25)])
        else:
            rows.append((j, signs[j], 1.))
    label, sign, p = np.array(rows).T
    phases = label*alpha + (sign < 0)*pi
    diff = phases[None, :] - phases[:, None]
    near = (label[None, :] - label[:, None]) % q
    adjacency = ((near == 1) | (near == q-1)) * (np.sin(diff) > 0) * np.sqrt(np.outer(p, p))
    x = np.sqrt(p/q)*np.exp(-1j*phases)
    M = 1/(1+cos(pi/q))
    B = M*(np.eye(len(rows))-adjacency)
    assert abs(np.vdot(x, B @ x).imag - sqrt(M/2)) < 1e-12
    return B


def check_minimal(q):
    M = 1/(1+cos(pi/q))
    Q = (shift(2*q, (q-1)//2)+shift(2*q, (q+1)//2))/2
    Bop = M*(np.eye(2*q)-Q)
    Bnum = phase_bins(q, q == 3)
    for B in (Bop, Bnum):
        assert np.all(B - np.diag(B.diagonal()) <= 0)
        assert np.linalg.eigvalsh(B+B.T)[0] > -1e-12
        assert abs(np.linalg.norm(B-B.T, 2)/2 - sqrt(M/2)) < 1e-12
    assert abs(np.linalg.norm(Bop, 2)-1) < 1e-12
    w = sampled_radius(Bnum)
    assert abs(w-1) < 1e-12
    larger = np.linalg.norm(Bnum, 2)
    assert larger > 1+1e-6
    print(f"q={q:2d} n_op={2*q:2d} n_w={len(Bnum):2d} skew={sqrt(M/2):.10f} "
          f"sampled w={w:.10f} op on smaller={larger:.10f}")


def template(rng, A, t):
    """Test tensor converses and recover the colored compression on test vectors."""
    assert np.allclose(A, A.T) and np.all(A >= 0) and np.all(A.diagonal() == 0)
    spectrum = np.linalg.eigvalsh(A)
    assert spectrum.min() >= -1/(t-1)-1e-12
    assert abs(spectrum.max()-1) < 1e-12
    for _ in range(10):
        n = 9
        rho = rng.dirichlet(np.ones(n))
        Q = sum(p*shift(n, j) for j, p in enumerate(rho))
        d = rng.uniform(.25, .95)
        m = min(d, (t-1)*(1-d))
        while np.max(abs(d-m*np.fft.fft(rho))) > 1:
            m *= .95
        B = d*np.eye(n*len(A)) - m*np.kron(A, Q)
        assert np.linalg.norm(B, 2) <= 1+2e-12
        assert np.linalg.eigvalsh(B+B.T)[0] >= -2e-12
        assert np.allclose(B @ B.T, B.T @ B)
        assert np.min(np.abs(np.linalg.eigvals(B)-(d-m*np.fft.fft(rho)[1]))) < 1e-10
        x = rng.normal(size=len(B))+1j*rng.normal(size=len(B))
        x /= np.linalg.norm(x)
        s = abs(x)
        C = np.eye(len(B))-(B+B.T)/2
        U = s[:, None]*np.repeat(np.eye(len(A)), n, axis=0)
        X = U.T @ C @ U
        assert np.linalg.eigvalsh(X)[0] >= -1e-12 and np.min(X) >= -1e-12
        assert abs(X.trace()-(1-d)) < 1e-12
        assert abs(X.sum()-(1-s @ B @ s)) < 1e-12
        assert X.sum() <= t*X.trace()+1e-12


if __name__ == "__main__":
    rng = np.random.default_rng(413)
    for q in (3, 5, 7, 9, 11, 13, 17, 21):
        check_minimal(q)
    failed = sampled_radius(phase_bins(3))
    assert failed > 1.005
    print(f"four-vertex triangle sampled radius {failed:.10f} (must exceed one)")
    for q in (3, 5, 7):
        template(rng, (shift(q, 1)+shift(q, -1))/2, 1+1/cos(pi/q))
    template(rng, (np.ones((4, 4))-np.eye(4))/3, 4)
    star = np.zeros((5, 5))
    star[0, 1:] = star[1:, 0] = .5
    template(rng, star, 2)
    print("50 normal tensor constructions and compressions passed")
