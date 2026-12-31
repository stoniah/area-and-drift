"""LP discovery with exact rational rechecking of every reported exclusion.
Requires NumPy 2.2.5 and SciPy 1.15.3. No solver tolerance enters the recheck.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import gcd, pi, tan
import numpy as np
from scipy.optimize import linprog


def lower(n):
    x = F(355,113*2*(n+1))
    return (1-x*x/2+x**4/24-x**6/720)**(n+1)


def xy(angle):
    # Gaussian rational on the exact unit circle.
    a,b = round(tan(angle/2)*10**7),10**7
    return b*b-a*a,2*a*b,b*b+a*a


@lru_cache(None)
def values(t,k):
    a,b,d = xy(t)
    x,y = 1,0
    for _ in range(k):
        x,y = x*a-y*b,x*b+y*a
    return x,y,d**k


def exact_bound(labels,samples):
    num = [0]*len(labels)
    scale = 10**12
    total = 0
    for t,ang,w in samples:
        c,s,D = xy(ang)
        assert c*c+s*s==D*D
        assert w>0
        total += w
        for i,k in enumerate(labels):
            x,y,d = values(t,k)
            assert x*x+y*y==d*d
            # Re(conj(direction)*(1-exp(-i*k*t))), rounded downward.
            num[i] += w*((c*(d-x)+s*y)*scale//(d*D))
    if min(num)<=0:
        return F(1)
    return F(total*scale,min(num))


def attempt(labels,emit=None):
    n = len(labels)
    cap = lower(n)
    t = np.linspace(0,pi,18*max(labels)+1)
    Z = 1-np.exp(-1j*np.outer(t,labels))
    rows = Z.real.copy()
    phases = list(zip(t,np.zeros_like(t)))
    for turn in range(10):
        opt = linprog(-np.ones(n),A_ub=rows,b_ub=np.ones(len(rows)),method="highs")
        assert opt.success
        if -opt.fun<float(cap):
            samples = [(float(u),float(v),int(round(w*10**10)))
                for (u,v),w in zip(phases,-opt.ineqlin.marginals) if w>1e-10]
            bound = exact_bound(labels,samples)
            if bound<cap:
                if emit is not None:
                    emit(labels,samples)
                return bound,turn
        scores = Z @ opt.x
        ix = abs(scores)>1+1e-10
        if not ix.any():
            break
        angles = np.angle(scores[ix])
        rows = np.vstack([rows,(np.exp(-1j*angles[:,None])*Z[ix]).real])
        phases += list(zip(t[ix],angles))
    return None,turn


def check(n,patterns):
    excluded = [0,0]
    worst = F(0)
    unresolved = []
    for labels in patterns:
        if gcd(*labels)!=1 or labels==tuple(range(1,n+1)):
            continue
        b,it = attempt(labels)
        if b is None:
            unresolved.append(labels)
        else:
            assert b<lower(n)
            excluded[int(it>0)] += 1
            worst = max(worst,b)
    print(n,*excluded,len(unresolved),round(float(worst),9),round(float(lower(n)),9),
          unresolved[:2],flush=True)


if __name__=="__main__":
    print("n real_only with_angles unresolved max_certified_bound benchmark_lower examples_unresolved")
    for n in range(2,7):
        check(n,combinations(range(1,13),n))
    print("One skipped label")
    for n in range(7,19):
        check(n,combinations(range(1,n+2),n))
