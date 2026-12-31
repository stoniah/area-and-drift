"""Directed rational checks for the residue estimate. Standard library only.
Run drift_bluestein.py and drift_arc.py first for the earlier inputs.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import gzip

if not __debug__:
    raise RuntimeError("Run without -O")

PL, PU = F("3.14159"), F("3.14160")
G = F("2.411")
A = F("1.3")
assert F(".246") < (1-F(".2264"))/PU < (1-F(".2262"))/PL < F(".247")
assert F(".634")*(1-F(".2262"))/2 < F(".246")
assert 1-(F(".09")*PU)**2/2 > F(".959")
assert F(".628")*(1+1/F(".959")) < A
assert F(".09")*PU*F(".628")/F(".959") < F(".186")
assert 2*F(".634")*(F(".634")-F(".246")) < 1

# Strict lower bounds for the cosine coefficients. Odd bounds from drift_arc.
c = [F(x) for x in ("0",".2262",".00295",".191",".0105",".120",".017","0",".0055")]
e = G/4 - F(1,2) - sum(c[2::2])
o = G/4 - sum(c[1::2])
assert 0 < e < F(".070") and 0 < o < F(".070")
witness = Path(__file__).with_name("drift-witness.txt.gz")
N = 131072
with gzip.open(witness, "rt") as file:
    assert int(next(file)) == N
    raw = [(0, 0)] + [tuple(map(int, line.split()[1:])) for line in file]
assert len(raw) == N
b = {1:F(".634")}
for j, near in zip((2,4,6,8),(".078",".146",".185",".1068")):
    x,y = raw[j]
    assert x>0 and y>0 and raw[-j] == (x,-y)
    mid = F(near)
    rad = F(".0001")
    assert (mid-rad)**2 < F(y*y,x*x+y*y) < (mid+rad)**2
    assert 2*F(".0000000003") / F(x,10**20) < (F(".0004") - F(5*j*j,N*N))**2
    assert (mid-F(".0005"))**2 > 2*c[j]
    b[j] = mid+F(".0005")
    # Cosine moment from the real component of the normalized direction.
    assert F(x*x,x*x+y*y) > F(".9805")**2

def coeff(j):
    # pi times the truncated sine coefficient
    return sum((1 if l==0 else 2*c[l])*F(2*j,j*j-l*l)
               for l in range(9) if (l+j)%2)

for j in (3,5):
    assert (1-c[j])**2 + (abs(coeff(j))/PL + F(".070"))**2 < 1
print("Four calibrated pairs, two strict slacks and residual norms verified")

# Fixed-point grid. Each entry below is rounded up, except when computing
# a lower bound for a squared norm with the explicitly marked floor.
D = 10**9
def ceil(x):
    return -((-x.numerator * D)//x.denominator)

def upper_d(j,n):
    if (j+n)%2==0:
        return 0
    return (2*j*100000*D-1)//(314159*abs(j*j-n*n))+1

def lower_d(j,n):
    if (j+n)%2==0:
        return 0
    return (2*j*100000*D)//(314160*abs(j*j-n*n))

def bound(j):
    if j in (3,5):
        return 0
    if j==1:
        return 2*F(".246")*b[j]/F(".773")
    if j in b:
        return 2*A*b[j]/F(".98")
    assert coeff(j) > 0
    return 2*A*coeff(j)/PL/F(".93")

K, J = 512, 1200
bounds = [0]+[ceil(bound(j)) for j in range(1,J+1)]
assert sum(bounds[:257]) < 30*D
# For j>256, b^0_j <= 1/j since all retained indices are <=8.
assert (2+4*max(sum(c[1::2]),sum(c[2::2])))/PL/(1-F(8,256)**2) < 2
assert max(2+4*sum(c[2::2]),4*sum(c[1::2]))/PL/(1-F(8,256)**2) < 1
# For n<=512,j>1200, |d_jn| <= 1/j.
assert 2/(PL*(1-F(K,J)**2)) < 1
tail = ceil(2*A/F(".93")/J)
worst_lo,worst_hi = D,0
for n in range(1,K+1):
    # Parseval gives sum_j d_jn^2 = 1/4 at nonzero n.
    remain = D*D//4 - sum(lower_d(j,n)**2 for j in range(1,9) if j!=7)
    loss = ceil(2*A*F(".070")/F(".93") * F(1+isqrt(remain),D))
    positive = sum(bounds[j]*upper_d(j,n) for j in range(n+1,J+1,2))
    negative = sum(bounds[j]*upper_d(j,n) for j in range(n-1,0,-2))
    lo = 246000000 + lower_d(1,n) - (negative+D-1)//D - loss
    hi = 247000000 + upper_d(1,n) + (positive+D-1)//D + loss + tail
    assert lo > 24000000 and hi < 606000000, (n,lo,hi)
    if n in (2,4,6):
        assert lo > 170000000
    if n in (3,5):
        assert lo > 80000000
    worst_lo,worst_hi=min(lo,worst_lo),max(hi,worst_hi)
print("Finite lower and upper enclosures in billionths",worst_lo,worst_hi)
# For n>512 split j at 256, use Cauchy on the high part.
loss = 30*F(2*256,1)/PL/(K*K-256**2) + A/F(".93")*(F(1,16)+F(".070"))
assert F(".246")-loss > F(".01")
assert F(".247")+F(2,1)/PL/(K*K-1)+loss < F(".628")
print("Uniform tail and Bernstein closure passed")

# A separate finite certificate for unused order 7.
rows = (2,4,6,8,10,12,14,16)
mid = [F(i,10**6) for i in [78027,145956,185045,106800,79122,63786,53688,46447]]
tol = [F(i+8,10**6) for i in [57,127,202,291,403,554,774,1133]]
coef = [F(i,10**6) for i in [-887116,-485873,-799984,522762,126640,60622,39378,42309]]
for j,m,t in zip(rows,mid,tol):
    x,y = raw[j]
    assert x>0 and y>0 and raw[-j] == (x,-y)
    rad = F(1,10**6)
    assert (m-rad)**2 < F(y*y,x*x+y*y) < (m+rad)**2
    assert 2*F(".0000000003") / F(x,10**20) < (t-rad-F(5*j*j,N*N))**2
    if j<=6:
        assert F(x*x,x*x+y*y) > (1-c[j]-F(".0006")+t)**2

def comb(j):
    total = sum(v*4*k/(k*k-j*j) for v,k in zip(coef,rows))
    return total/(PL if total>0 else PU)
assert comb(1)<-F(".9782")
for j in range(3,401,2):
    assert comb(j)<F(".0006")+int(j==7)
assert sum(abs(v)*4*k/(401**2-k*k) for v,k in zip(coef,rows))/PL < F(".0006")
left = sum(v*m-abs(v)*t for v,m,t in zip(coef,mid,tol))
left += F(".9782")*c[1] - F(".0006")*(G/4-c[1])
assert left>F(".006")
upper = (F(2,7)+sum(28*(c[j]+F(".0006"))/(49-j*j) for j in (2,4,6))-28*c[8]/15)/PL
assert coeff(7)/PU-F(".070")>0 and upper<F(".106")
assert (1-F(".006"))**2 + F(".106")**2 < 1
print("Seventh slack proved, c7 lower and b7 upper in millionths",
      left*10**6//1, 1+upper*10**6//1)
