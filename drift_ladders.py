"""High-precision diagnostics for the q+1 jump construction and correction.

Run python3 -W error -B drift_ladders.py using mpmath 1.3.0 and numpy 2.2.5.
No data files or external calls. Dense samples do not certify interval inequalities.
"""
from math import gcd
import mpmath as mp
import numpy as np

mp.mp.dps = 65
pi, sin, cos = mp.pi, mp.sin, mp.cos


def solve(q,p,J,peaks_only=False,polynomial=False):
    m = q//2
    T = (2*J+1)*q+2*p
    h = mp.mpf(q)/T
    u = [1-mp.mpf(2*j)/q for j in range(m+1)]
    def b(k):
        a = mp.mpf((k*p)%q)/q
        return 4*a*(1-a)
    L = [1]+[2*(k*J+k+(k*p)//q)+1-k for k in range(1,m+1)]
    for k,l in enumerate(L):
        assert (k+l)%2==1 and abs((l-k/h)**2-1+b(k)) < mp.mpf('1e-50')
    D = mp.matrix([[1-cos(2*pi*k*j/q) for j in range(1,m+1)] for k in range(1,m+1)])
    c0 = list(mp.lu_solve(D,mp.matrix([pi**2/2*b(k) for k in range(1,m+1)])))
    def unpack(Y):
        w = [h*h*c for c in Y[:m]]
        w = [1-sum(w)]+w
        ts = [l*pi+h*h*e for l,e in zip(L,Y[m:])]
        return w,ts
    def system(*Y):
        w,ts = unpack(Y)
        peaks = [(-1)**k*(sum(z*cos(t*h*v) for z,v in zip(w,u))-cos(t))
                 for k,t in enumerate(ts)]
        station = [(sin(t)-sum(z*h*v*sin(t*h*v) for z,v in zip(w,u)))/h**2 for t in ts]
        return station+[(peaks[k]-peaks[0])/h**2 for k in range(1,m+1)]
    root = mp.findroot(system, tuple(c0+[0]*(m+1)),tol=mp.mpf("1e-49"))
    assert max(map(abs,system(*root)))<mp.mpf("1e-40")
    w,ts = unpack(root)
    assert min(w)>0
    ts += [pi*T-ts[k] for k in range(q-1-m,0,-1)]
    assert len(ts)==q
    if peaks_only:
        return h,T,u,ts
    W = [(1-z*h*v)/2*mass for v,mass in zip(u,w) for z in (-1,1)]
    X = [1+z*h*v for v in u for z in (-1,1)]
    def z(t):
        return sum(a*(1-mp.exp(-mp.j*t*x)) for a,x in zip(W,X))
    M = 1/abs(z(ts[0]))
    if polynomial:
        return T,ts,W,X,M
    C = M*sum(a*x*(2-x) for a,x in zip(W,X))
    for k,t in enumerate(ts):
        assert abs(M*z(t) - (-1)**(k+1)*mp.exp(-mp.j*t)) < mp.mpf('1e-41')
    mat, rhs = [],[]
    for v in u:
        if v != 1:
            mat.append([(-1)**k*(cos(t*h*v)-cos(t*h)) for k,t in enumerate(ts)])
            rhs.append(h*h*(1-v*v))
        if v != 0:
            mat.append([(-1)**k*t*h*sin(t*h*v) for k,t in enumerate(ts)])
            rhs.append(2*h*h*v)
    weights = list(mp.lu_solve(mp.matrix(mat),mp.matrix(rhs)))
    assert min(weights)>0
    intercept = 1-h*h-sum(a*(-1)**k*(cos(t*h)-cos(t)) for k,(a,t) in enumerate(zip(weights,ts)))
    assert intercept>0 and abs(M*intercept+sum(weights)-C)<mp.mpf("1e-40")
    def gap(v):
        return (intercept+sum(a*(-1)**k*(cos(t*h*v)-cos(t)) for k,(a,t) in enumerate(zip(weights,ts)))
                -1+(h*v)**2)/h**4
    curv = []
    for v in u:
        assert abs(gap(v))+abs(mp.diff(gap,v)) < mp.mpf("1e-36")
        curv.append(mp.diff(gap,v,2))
    assert min(curv)>0
    # Compare the first two derivatives at sampled active aliases with direct formulas.
    for t in ts:
        f = lambda x: abs(z(x))**2
        assert abs(mp.diff(f,t)) < mp.mpf("1e-41") and mp.diff(f,t,2)<0
    for v in np.linspace(.001,2.1,221):
        assert gap(mp.mpf(v))>mp.mpf('-1e-36')
    # Sample the full period on a separate double-precision grid.
    grid = np.linspace(0,np.pi*T,60*T+1)
    vals = sum(float(a)*(1-np.exp(-1j*grid*float(x))) for a,x in zip(W,X))
    assert max(abs(vals))*float(M)<1+1e-10
    # Invert the continuous envelope to obtain the scaled sixth order gap.
    r,s = mp.findroot(lambda x,y: (cos(x*y)-cos(y)-1/M,sin(y)-x*sin(x*y)),
                      (h,pi-pi*h*h))
    phase_limit = pi**2/12*sum(a*(1-v*v)**2 for a,v in zip(c0,u[1:]))
    series = 2*sum(b(k)*mp.zeta(4,mp.mpf(k)/q)/q**4 for k in range(1,q+1))
    assert abs(series-phase_limit)<mp.mpf("1e-52")
    observed = (1-r*r-C/M)/r**6
    return (M,C,min(curv),min(weights[1:])/h**4,observed,series)


if __name__ == "__main__":
    print("q p J cap efficiency scaled_min_curvature min_high_weight/h^4 scaled_gap limiting_gap")
    for q in range(2,10):
        for p in range(1,q):
            if gcd(p,q)!=1:
                continue
            for J in (10,80):
                print(q,p,J,*(mp.nstr(v,11) for v in solve(q,p,J)),flush=True)
