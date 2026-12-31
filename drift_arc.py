"""Rational scalar checks for the long positive interval.
The large-witness inequalities are separately checked by drift_bluestein.py.
"""
from pathlib import Path
from fractions import Fraction as F
import gzip
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")

PL,PU = F(314159,100000),F(314160,100000)
assert 3 < PL < PU
# Classic Machin formula with directed alternating bounds.
def atan(q,m):
    return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(m))


assert PL<16*atan(5,6)-4*atan(239,3)
assert 16*atan(5,7)-4*atan(239,2)<PU
lo,hi = F("0.6335452519558"), F("0.6335452519590")
N = 131072
gap = hi-lo+F(5,N*N)
assert gap<F("0.0000000003")
assert (1-F(".2262"))**2>1-lo**2
assert (1-F(".2264"))**2<1-(hi+F(5,N*N))**2
assert PU*(F(".63374")-F(".2261")**2/(2*F(".63374")))/F(".7735")<F("2.411")
indices = (2,4,6)
centers = [F(i,1000) for i in (78,146,185)]
tol = F(45,100000)
with gzip.open(Path(__file__).with_name("drift-witness.txt.gz"),"rt") as fh:
    assert int(next(fh))==N
    dual = [(0,0)]
    for s in fh:
        _,a,b=map(int,s.split())
        dual.append((a,b))
assert len(dual)==N
for k,m,low in zip(indices,centers,[2,10,16]):
    a,b=dual[k]
    assert (a,b)==dual[N-k][:1]+(-dual[N-k][1],)
    assert a>0 and b>0
    norm2=a*a+b*b
    assert a>14*10**17
    # Imaginary part of the normalized dual direction.
    rad=F(1,10000)
    assert (m-rad)**2 < F(b*b,norm2) < (m+rad)**2
    assert 2*gap/F(a,10**20) < (tol-rad-F(5*k*k,N*N))**2
    # Stronger than c >= b^2/2 is unnecessary.
    assert (m-tol)**2>2*F(low,1000)
print("Three even sine intervals and cosine lower bounds passed")

for coeff,target,neg,tail,low in [
        ((-1367,390,84),3,1009,4,191),((-841,-826,626),5,857,5,120)]:
    A = [F(v,1000) for v in coeff]
    def upper(j):
        s = sum(a*4*k/(k*k-j*j) for k,a in zip(indices,A))
        return s/(PL if s>0 else PU)
    assert upper(1)<-F(neg,1000)
    for j in range(3,51,2):
        assert upper(j)<F(tail,1000)+int(j==target)
    assert sum(abs(a)*4*k/(51**2-k*k) for k,a in zip(indices,A))/PL<F(tail,1000)
    lb = sum(a*m-abs(a)*tol for a,m in zip(A,centers))
    lb += F(neg,1000)*F(".2262")-F(tail,1000)*(F("2.411")/4-F(".2262"))
    assert lb>F(low,1000)
    print("Odd cosine order",target,"lower bound in millionths",lb*10**6//1)

# Bernstein check of polynomial on [-.9604,1].
q=F(9,100)*PL
assert 1-q*q/2+q**4/24<F(".9604")
def poly(x):
    a,b=1,x
    y=F("-0.411")
    for weight in (226,2,191,10,120,16):
        y+=F(weight,500)*(1+b)
        a,b=b,2*x*b-a
    return y


def bernstein(l,r):
    # Determine coefficients in power basis on [0,1] via exact interpolation.
    t=[F(i,6) for i in range(7)]
    a=[poly(l+(r-l)*x) for x in t]
    for k in range(1,7):
        a[k:]=[(a[i]-a[i-1])/(t[i]-t[i-k]) for i in range(k,7)]
    p=[a[-1]]
    for i in reversed(range(6)):
        p=[a[i]-t[i]*p[0]]+[p[j-1]-t[i]*p[j] for j in range(1,len(p))]+[p[-1]]
    return [sum(p[j]*F(comb(i,j),comb(6,j)) for j in range(i+1)) for i in range(7)]


nodes=[F("-.9604"),F("-0.8"),F("-0.5"),F(0),F(".5"),F(1)]
lb=min(min(bernstein(l,r)) for l,r in zip(nodes,nodes[1:]))
print("Polynomial lower bound in millionths",lb*10**6//1)
assert lb>F(1,1000)
