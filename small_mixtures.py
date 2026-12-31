"""Exact projection sums and exterior interpolation checks. SymPy 1.14."""
from itertools import combinations
from sympy import Matrix, Rational as Q, diag, eye, zeros, ones


def build(k, d, t):
    n, h = k+d, k-d
    q = (n-h*h)//2
    assert 0 <= h and q >= 0
    pairs = [2*j+2 for j in range(1, h) for _ in range(h-j)]
    pairs.extend(Q(i+1, q+1) for i in range(q))
    assert len(pairs) == d
    values = [2]*h
    for s in pairs:
        values += [s, 2-s]
    C = zeros(n)
    indices = set(range(n))
    for i, x in enumerate(values):
        if x < 0:
            j = min(j for j in indices if values[j] == -x)
            indices -= {i, j}
            C[i, j] = C[j, i] = 1
    for i in indices:
        for j in indices:
            C[i, j] = Q(1, values[i]+values[j])
    assert (diag(*values)*C+C*diag(*values)).to_DM().rank() == 1
    inv = C.inv()
    frames, duals = [], []
    for z in [t, -t]:
        F, L = zeros(n, k), zeros(k, n)
        for i in range(h):
            F[i, i] = L[i, i] = 1
        for j, s in enumerate(pairs):
            i = h+2*j
            F[i, h+j], F[i+1, h+j] = 1, z
            L[h+j, i], L[h+j, i+1] = Q(s, 2), Q(2-s, 2*z)
        frames.append(F)
        duals.append(L)
    frames += [C*F for F in frames]
    duals += [L*inv for L in duals]
    return frames, duals


def wedge(A):
    return Matrix([A[list(I), :].det() for I in combinations(range(A.rows), A.cols)])


def gram(frames, duals):
    n, k = frames[0].shape
    Z = Matrix.hstack(*(wedge(F) for F in frames))
    L = []
    for i, F in enumerate(frames):
        # Solve for correcting forms killing the tangent at F and
        # separating the other three wedges, independently of the proof.
        tangent = []
        for j in range(k):
            for r in range(n):
                Y = F.copy()
                Y[:, j] = eye(n)[:, r]
                tangent.append(wedge(Y))
        D = Matrix.hstack(*tangent)
        T = Matrix.hstack(*D.T.nullspace())
        assert (Z.T*T).to_DM().rank() == 3
        ell = wedge(duals[i].T)
        u, params = (Z.T*T).gauss_jordan_solve(eye(4)[:, i]-Z.T*ell)
        L.append(ell + T*u.subs({v: 0 for v in params}))
        assert D.T*L[-1] == D.T*ell
    L = Matrix.hstack(*L).T
    assert L*Z == eye(4)
    B = eye(Z.rows)-Z*L
    G = L.T*L+B.T*B
    assert G*Z == L.T
    # [L; B] has a left inverse, certifying strict positivity of its Gram matrix.
    assert Z.row_join(eye(Z.rows))*L.col_join(B) == eye(Z.rows)
    return Z.rows


def verify(k, d, full=False):
    for den in (10, 100, 1000):
        frames, duals = build(k, d, Q(1, den))
        if all(F.row_join(H).to_DM().rank() == k+d for F, H in combinations(frames, 2)):
            break
    else:
        raise AssertionError("Try smaller slopes")
    mean = zeros(k+d)
    for F, L in zip(frames, duals):
        assert L*F == eye(k)
        mean += F*L/4
    assert mean.to_DM().rank() == 1 and mean.trace() == k
    print("k,d", k, d, "denominator", den, "rank", mean.to_DM().rank(),
          "Gram dimension", gram(frames, duals) if full else "not computed", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    triple = [eye(3)-eye(3)[:, i]*(3*eye(3)[i, :]-2*ones(1, 3)) for i in range(3)]
    assert sum(triple, zeros(3)) == 2*ones(3)
    assert all(P*P == P and P.to_DM().rank() == 2 for P in triple)
    verify(4, 3, True)
    for k, d in [(4, 4), (5, 3), (6, 3), (7, 4), (10, 6), (15, 10)]:
        verify(k, d)
