"""Synthetic search for a negative scalar trace gap below the certified interval."""
import numpy as np
from scipy.optimize import minimize

P0 = 1.167278434089246


def grad(z, p):
    return np.sign(z)*abs(z)**(p-1)


def biv(m):
    a,b,c,d = m
    return np.array([1.,a*d-b*c,b,c,d,-a])


def ratio(x, p):
    t, u = biv(x[:4]), biv(x[4:])
    gt, gu = grad(t,p), grad(u,p)
    J = [1,0,3,2,5,4]
    D = t @ u[J]
    Q = gt @ gu[J]
    # Stable computation of Zt*Zu-AB for very close planes.
    tu = np.outer(t,u)
    denom = ((tu-tu.T)*(grad(tu,p)-grad(tu.T,p))).sum()/2
    return (D*Q)/denom if denom > 1e-10 else 1.


def search(p, seed, n):
    rng = np.random.default_rng(seed)
    dist = []
    for i in range(n):
        X = rng.normal(size=8)
        if i%2:
            X[4:] = X[:4]+rng.random()*X[4:]
        out = minimize(ratio,X,args=(p,),method="L-BFGS-B",bounds=[(-4,4)]*8,
                       options={"maxiter":200,"ftol":2e-11})
        dist.append((out.fun,out.x))
    print("p, minimum ratio, x:", p, *min(dist, key=lambda a:a[0]),flush=True)


if __name__ == "__main__":
    for p in (P0,1.18,1.20,1.25,1.33):
        search(p,5401,120)
