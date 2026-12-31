"""Tests for rank-order.md. Run with Python 3, SymPy and NumPy without -O."""
import numpy as np
import sympy as sp

if not __debug__:
    raise RuntimeError("Run without -O")


def symbolic():
    """Differentiate the profile including an arbitrary penalty; test exact endpoints."""
    t, u, c, d, v, R, a, lam, delta = sp.symbols("t u c d v R a lam delta")
    s, h, w, z = sp.symbols("s h w z")
    K = sp.Function("K")
    Y = c*c + d*d
    p = a + lam*t**4/R**2
    g = 1+delta*t*t+(sp.Rational(1,32)+t*t)*Y+u*v-p*v**2/2-R**2*K(v/R)
    y = (t,u,c,d)
    D = sp.Matrix([s,h,w,z])
    mixed = sp.Matrix([g.diff(i,v) for i in y])
    constrained = sp.hessian(g,y)-mixed*mixed.T/g.diff(v,2)
    assert sp.simplify(-g.diff(v,2) - p - K(v).diff(v,2).subs(v,v/R)) == 0
    claimed = ((2*delta+2*Y-6*lam*t*t*v*v/R**2)*s*s+8*t*s*(c*w+d*z)
               +(sp.Rational(1,16)+2*t*t)*(w*w+z*z)-(h-p.diff(t)*v*s)**2/g.diff(v,2))
    assert sp.cancel((D.T*constrained*D)[0]-claimed) == 0
    # In the flat region eliminate K and then use the exact derivative on each graph.
    g = (g + R**2*K(v/R)).expand().subs({c:0,d:0})
    X = sp.diag(t+u,t-u)
    B = sp.diag(g.diff(t)+g.diff(u), g.diff(t)-g.diff(u))/(2*g)
    I = sp.eye(2)
    P = I.col_join(X)*((I-B*X).row_join(B))
    b, tau, L = sp.Rational(1,1000), sp.Rational(1,100), sp.Rational(1,1000)
    for radius in (sp.Rational(1,100), sp.Rational(1,10**5), sp.Rational(1,10**9)):
        for V in (0,b*radius):
            A = sp.zeros(4,4)
            for i in (-1,1):
                for j in (-1,1):
                    sub = {t:i*tau*radius, v:j*V, R:radius, lam:L,
                           a:L*tau**4*radius**2/4, delta:L*tau**2*b**2*radius**2/8}
                    sub[u] = (p*v).subs(sub)
                    p0 = P.subs(sub)
                    assert p0*p0 == p0
                    A += p0/4
            z0 = A[3,3]
            assert A == sp.diag(1-z0,1-z0,z0,z0)
            if not V:
                assert z0 > 0
            else:
                assert z0 == -L*tau**4*b**2*radius**4/(4*g.subs(sub))
                assert z0 < -L*tau**4*b**2*radius**4/8
    print("Exact envelope Hessian and six signed projection averages passed")


def numerical():
    """Independently compute both full determinants and compressed formulas in (7)."""
    rng = np.random.default_rng(815803)
    worst = 0.
    count = 0
    for r, m, l in ((1,1,1),(3,1,2),(4,2,4),(12,4,8),(20,1,20)):
        # l active angles, dimension n = r + m + l
        k = r+m
        n = k+l
        eye = np.eye(n)
        U, W, V = eye[:, :r], eye[:, r:k], eye[:, k:]
        Q = U @ U.T
        for iteration in range(60):
            eta = 2.**(-7-iteration % 4)
            J = eye.copy()
            J[r:,r:] = np.linalg.qr(rng.standard_normal((m+l,m+l)))[0]
            base = J @ eye[:,:k]
            ang = rng.random(l)*np.pi/2
            ang[:iteration % (l+1)] = 16*eta*rng.random(iteration % (l+1))
            if iteration % 3 == 0:
                ang[-1] = np.pi/2
            s, c = np.sin(ang), np.cos(ang)
            T = eye[:,:k].copy()
            T[:,:l] = U[:,:l]*c + V*s
            N = -U[:,:l]*s + V*c
            idx = np.nonzero(s<=16*eta)[0]
            big = np.nonzero(s>16*eta)[0]
            Tb, Ts = T.copy(), T.copy()
            Tb[:,idx] = U[:,idx]
            Ts[:,big] = U[:,big]
            # Ellipsoidal areas ensure both projection inequalities, with
            # E_T bounded by ||G-I|| since G >= I.
            B = rng.standard_normal((n,n))
            G = eye + eta*B.T @ B/np.linalg.norm(B,2)**2

            def left(Y):
                return np.linalg.solve(Y.T @ G @ Y,Y.T @ G)

            def area(Y):
                return np.linalg.slogdet(Y.T @ G @ Y)[1]/2

            P, P0 = T @ left(T), base @ left(base)
            E, H = P-T @ T.T, Q @ (P0-base @ base.T) @ (eye-Q)
            assert np.linalg.norm(E,2) <= eta+1.e-13
            d = T[:,:l].T @ E @ N
            dp = U[:,:l].T @ H @ J @ V
            loss = r-np.trace(Q @ P)
            L = s @ s
            assert abs(loss - L - (s*c) @ np.diag(d)) < 1.e-12
            X = (eye-Q) @ T @ T.T @ Q
            assert loss >= np.trace(H @ X)-592*eta**2*L-6*eta*m-1.e-12
            for sign, coef, full in ((-1,d,left(T) @ Tb), (1,dp,left(base) @ J @ Ts)):
                small = np.diag(c[idx])+sign*coef[np.ix_(idx,idx)]*s[idx]
                error = abs(np.linalg.det(small)-np.linalg.det(full))
                worst = max(worst,error)
                assert error < 1.e-12
            lo = area(base)+np.log(np.linalg.det(left(base) @ J @ Ts))-eta*ang[big].sum()-np.pi*eta*m
            hi = area(base)-np.log(np.linalg.det(left(T) @ Tb))+eta*ang[big].sum()+np.pi*eta*m/2
            assert lo <= area(T) <= hi
            count += 1
    print(f"{count} angle trials passed. Largest determinant discrepancy {worst:.3g}")


if __name__ == "__main__":
    symbolic()
    numerical()
