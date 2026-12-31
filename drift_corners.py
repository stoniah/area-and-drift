"""Lift a fine dual grid in both directions. No external files or data.
Uses the equal-peak system in drift_ladders.py, mpmath 1.3.0 and numpy 2.2.5.
"""
from functools import lru_cache
import mpmath as mp
from drift_ladders import solve, pi, sin, cos


@lru_cache(None)
def beta(N):
    ans = [mp.mpf(0)]*N
    for k in range(1,(N+1)//2):
        x = mp.mpf(k)/N
        S = (mp.zeta(4,x)+mp.zeta(4,1-x))/N**4
        B = (mp.zeta(3,x)-mp.zeta(3,1-x))/N**3
        ans[N-k] = (k*S-B)/N
        ans[k] = S-ans[N-k]
    if N%2==0:
        ans[N//2] = mp.zeta(4,mp.mpf('.5'))/N**4
    return [4*a/pi**2 for a in ans]


def compare(q,p,J,L=5,eta=mp.mpf('.20')):
    N = q*L
    if q==1:
        T = 2*J+1
        h = mp.mpf(1)/T
        u = [mp.mpf(1)]
        ts = [mp.findroot(lambda x: sin(x)-h*sin(h*x),pi)]
    else:
        h,T,u,ts = solve(q,p,J,peaks_only=True)
    fixed = [h**4*(1-eta)*beta(N)[n] for n in range(q,N)]
    def lift(sign):
        indices = [sign*n if n%q==0 else n for n in range(N)]
        taus = [ts[n%q]+pi*T*(n//q) for n in indices]
        def row(v,order):
            if order==0:
                return [(-1)**n*(cos(t*h*v)-cos(t*h)) for n,t in zip(indices,taus)]
            if order==1:
                return [(-1)**n*t*h*sin(t*h*v) for n,t in zip(indices,taus)]
            return [(-1)**n*(t*h)**2*cos(t*h*v) for n,t in zip(indices,taus)]
        mat,rhs = [],[]
        def add(coeff,y):
            mat.append(coeff[:q])
            rhs.append(y-mp.fdot(coeff[q:],fixed))
        for v in u:
            if v!=1:
                add(row(v,0),h*h*(1-v*v))
            if v!=0:
                add(row(v,1),2*h*h*v)
        weights = list(mp.lu_solve(mp.matrix(mat),mp.matrix(rhs)))+fixed
        assert min(weights)>0
        def gap(v):
            return (h*h*(v*v-1)+mp.fdot(weights,row(v,0)))/h**4
        for v in u:
            assert abs(gap(v))+abs(mp.diff(gap,v))<mp.mpf('1e-36')
            assert 2*h*h > mp.fdot(weights,row(v,2))
        # Sample all the added contacts and an offset grid to look for sign failures.
        for j in range(N+1):
            v = 1-mp.mpf(2*j)/N
            assert gap(v)>-mp.mpf('1e-36')
        for j in range(10*N):
            assert gap((j+mp.mpf('.5'))/(5*N))>-mp.mpf('1e-36')
        return 1-h*h-sum(w*(-1)**n*(cos(t*h)-cos(t))
                       for n,t,w in zip(indices,taus,weights))
    width = (lift(1)-lift(-1))/h**3
    target = 4*(1-eta)*sum(n*beta(N)[n] for n in range(q,N,q))
    full = 16*mp.zeta(3)/(pi*pi*q**3)
    assert 0<width<full and 0<target<full
    return width/target, target/full, full


if __name__=="__main__":
    print("q p J measured_over_fine_limit fine_over_full_limit full_limit")
    for q,p in [(1,0),(2,1),(3,1),(4,3),(5,2),(6,5),(7,3)]:
        for J in (50,500):
            print(q,p,J,*(mp.nstr(v,11) for v in compare(q,p,J)),flush=True)
