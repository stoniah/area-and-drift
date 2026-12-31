"""Finite labels left by the runner classifications and the two-phase estimate."""
from fractions import Fraction as F
from math import gcd


def cases(n):
    if n==5:
        v = [(1,3,4,5,9),(1,2,3,5,8),(1,3,4,5,18),(1,4,5,6,7),
             (1,3,4,5,11),(1,7,8,9,15),(2,5,7,8,9),(2,3,5,8,19),
             (3,5,8,9,13),(3,5,8,11,13),(1,3,4,5,27),(1,4,5,6,27)]
        for s in range(1,4):
            v.extend([(1,2,3,4,5*s),(1,3,4,7,5*s)])
    else:
        assert n==6
        v = [(1,2,5,6,7,8),(2,5,6,8,10,11),(1,4,5,6,7,22),
             (1,2,3,5,8,18),(2,3,5,6,8,11),(2,5,6,7,8,11),
             (1,3,4,5,18,46),(1,3,4,5,7,24),(1,4,5,6,7,33)]
        for s in range(1,8):
            v.extend([(1,2,3,4,5,6*s),(1,3,4,5,9,6*s)])
        for a in range(-14,15):
            for b in range(-14,15):
                v.append(tuple(map(abs,(a,b,a+b,2*a+b,3*a+b,3*a+2*b))))
    return sorted({tuple(sorted(x)) for x in v if min(x)>0 and len(set(x))==n
                   and gcd(*x)==1}-{tuple(range(1,n+1))})


def lower(n):
    # Machin's identity with alternating upper/lower bounds.
    def series(m,d):
        return sum(F((-1)**k,(2*k+1)*m**(2*k+1)) for k in range(d))
    upper = 16*series(5,7)-4*series(239,2)
    assert upper<F(355,113)
    x = F(355,113*2*(n+1))
    return (1-x*x/2+x**4/24-x**6/720)**(n+1)
