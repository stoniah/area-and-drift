"""Exact integer thresholds for the short-relation bound, conditional on B_j=L_j.

Uses only the Python standard library. The final row assumes this for j <= 6.
"""
from fractions import Fraction as F
from math import factorial, isqrt, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def atan_sum(q, count):
    return sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(count))


# Machin's identity and alternating series for 0 < 1/q < 1
LOW = 16*atan_sum(5,14)-4*atan_sum(239,5)
HIGH = 16*atan_sum(5,15)-4*atan_sum(239,4)
assert 3 < LOW < HIGH < F(22,7)


def cosine(q, upper):
    # cos(pi/q), q >= 3
    assert q >= 3
    x = (LOW if upper else HIGH)/q
    return sum((-1)**k*x**(2*k)/factorial(2*k)
               for k in range(13 if upper else 12))


def law(j, upper):
    return cosine(2*j+2, upper)**(j+1)


def test(n,j,h):
    m = law(n,False)
    b = law(j,True)
    c = max(F(1,2),cosine(h+1,False))
    assert 0 < b < 1 and c < 1
    return m*m*(c/(b*b)+(1-c)**2)-1


for n in range(2,8):
    heights = []
    for j in range(1,n):
        h = next(i for i in range(2,100) if test(n,j,i)>0)
        heights.append(h)
    limit = isqrt((n-1)**(n-1)*prod(heights)**2)
    print("n",n,"heights",heights,"largest label at most",limit)
assert heights == [2,2,3,4,6,10] and limit == 622080
