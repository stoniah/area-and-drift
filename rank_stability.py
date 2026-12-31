"""Seeded diagnostics for rank-stability.md. Run with NumPy, without -O."""
import numpy as np
from numpy.linalg import norm, qr, solve, svd
from numpy import trace as tr

if not __debug__:
    raise RuntimeError("Run without -O")
rng = np.random.default_rng(591212)
stats = {"discarded": 0, "trials": 0, "angular": 0., "traces": 0.}


def singular(B):
    return svd(B, compute_uv=False)


def fourth(B):
    return norm(singular(B),4)


def graph(B, Y):
    return qr(B+Y @ B)[0]


def trial(n,k,r,tau,condition):
    I = np.eye(n)
    U = I[:,:r]
    Q = U @ U.T
    T0 = I[:,:k]
    Q0 = T0 @ T0.T
    m = k-r
    W = np.zeros((n,m))
    W[r:] = qr(rng.standard_normal((n-r,m)))[0]
    V = np.column_stack((U,W))
    K = rng.standard_normal((n,n))
    K = tau*(K-K.T)/np.sqrt(n)
    T = solve(I-K, (I+K) @ V)
    # The residual subspace is in T after rotation. The original seed
    # subspace in U-perp is generally not in T and gives wrong angles.
    W = T @ svd(U.T @ T,full_matrices=True)[2][r:,:].T
    V = np.column_stack((U,W))
    B = T @ T.T
    w = rng.standard_normal((n,min(k,n-k)))
    w = qr(w)[0]
    M = I + condition*w @ w.T

    def oblique(F):
        return F @ solve(F.T @ M @ F, F.T @ M)

    P, P0 = oblique(T), oblique(T0)
    E, E0 = P-B, P0-Q0
    H = Q @ E0 @ (I-Q)
    Y = (I-B) @ Q @ B
    X = (I-Q) @ B @ Q
    Y0 = (I-Q0) @ X
    s = singular((I-B) @ U)
    L, S = s @ s, sum(s**4)
    signed = r-tr(Q @ P)
    residual = [
        tr(E @ Y)-(L-signed), tr(E0 @ Y0)-tr(H @ X),
        norm(Y)**2-L+S, fourth(B-Q)**4-m-2*S,
        (S-signed+tr(H @ X))-(m+S-tr((I-Q-H) @ P)-tr(H @ (I-Q) @ E @ Q)),
    ]
    assert max(map(abs,residual)) < 3.e-10
    stats["traces"] = max(stats["traces"],max(map(abs,residual)))
    GT = graph(T,Y)
    GV = graph(V,X)
    G0 = graph(T0,Y0)
    assert np.count_nonzero(singular((I-GV @ GV.T) @ G0)>1.e-10) <= m
    expected = s**3/np.sqrt(1+s*s*(1-s*s))
    for F,D in ((V,GT),(T,GV)):
        err = norm(singular((I-F @ F.T) @ D)-np.r_[expected,np.zeros(m)])
        assert err < 1.e-10
        stats["angular"] = max(stats["angular"],err)
    # Test the clipped-frame determinant argument before any global bound.
    for F,E1,D in ((T,E,Y),(T0,E0,Y0)):
        _,sigma,vt = svd(E1)
        high = vt[sigma>1]
        stats["discarded"] += len(high)
        clipped = (I-high.T @ high) @ D
        C = E1 @ clipped
        assert norm(C,2) <= .5+1.e-10
        sign,logdet = np.linalg.slogdet(I+C)
        assert sign==1 and abs(logdet-tr(C)) <= norm(C)**2+1.e-11
        vol = np.linalg.slogdet(I+clipped.T @ clipped)[1]/2
        assert vol <= norm(D)**2/2+1.e-11
        assert abs(tr(E1 @ (D-clipped))) <= fourth(E1)**4/2+1.e-11
        def logarea(Z):
            return np.linalg.slogdet(Z.T @ M @ Z)[1]/2
        assert logarea(graph(F,clipped))-logarea(F) >= logdet-vol-1.e-10
        assert norm(C)**2 <= (fourth(E1)*fourth(D))**2+1.e-10
    stats["trials"] += 1


if __name__ == "__main__":
    for n,k in [(4,2),(8,6),(10,3),(16,8),(20,13)]:
        for r in range(k+1):
            for tau in (0.,1.e-4,.07,.5,2.):
                for cond in (0.,.01,2.,23.,150.):
                    trial(n,k,r,tau,cond)
    assert stats["discarded"]>0
    print("Angle and frame trials",stats["trials"])
    print("Clipped singular directions",stats["discarded"])
    print("Max angular / trace residuals", f'{stats["angular"]:.3g}',f'{stats["traces"]:.3g}')
