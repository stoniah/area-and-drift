"""Exact certificate for the four-frequency one-sided tail obstruction."""
from fractions import Fraction as F
from math import comb,isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")

# Sine enclosures furnished by drift_arc.py and the four-contact theorem.
orders=(1,2,4,6)
sines=(63355,7800,14600,18500)
plus=(3123,867,786,440)
minus=(0,3106,1207,470)
scale=100000
q=F(39,20)

def center(b):
    a=isqrt(scale**2-b**2)
    # The true imaginary part differs by <= 45/100000.
    assert 0<b-45<b+45<scale
    assert (a-65)**2+(b+45)**2 <= scale**2
    assert (a+65)**2+(b-45)**2 >= scale**2
    assert 65**2+45**2<80**2
    return F(a,scale),F(b,scale)

vectors=[center(b) for b in sines]
assert sum(plus)+sum(minus)==9999
# Scalar product errors of the unit disk directions with (1,+/-q).
assert (1+q*q)*F(80,scale)**2<F(2,1000)**2

def homogeneous(j):
    # Coefficient of x^j (1-x)^(12-j) in D^6 (P_center - 7/1000),
    # D = (1-x)^2+x^2, exp(it)=(1-x+ix)^2 / D.
    value=F(0)
    for n,(a,b),l,r in zip(orders,vectors,plus,minus):
        for k in range(min(2*n,j)+1):
            if (j-k)%2 or j-k>2*(6-n):
                continue
            c,d=((a,b),(-b,a),(-a,-b),(b,-a))[k%4]
            value+=comb(2*n,k)*comb(6-n,(j-k)//2)*((l+r)*c+(l-r)*q*d)
    return value/10000-(F(7,1000)*comb(6,j//2) if j%2==0 else 0)

def split(coeff,depth=0):
    if min(coeff)>0:
        return 1,depth
    assert depth<20 and min(coeff[0],coeff[-1])>0
    left,right=[],[]
    row=coeff
    while row:
        left.append(row[0])
        right.append(row[-1])
        row=[(x+y)/2 for x,y in zip(row,row[1:])]
    m,i=split(left,depth+1)
    n,j=split(right[::-1],depth+1)
    return m+n,max(i,j)

def check():
    coeff=[homogeneous(j)/comb(12,j) for j in range(13)]
    leaves,depth=split(coeff)
    print("Rational polynomial passed",leaves,"leaves, depth",depth)
    print("Uniform lower bound on the true polynomial throughout [0,pi]: 1/200")
    # atan(39/20)=pi/4+atan(19/59), verify alpha < .7
    z=F(19,59)
    assert z-z**3/3+z**5/5<F(314159,10**6)
    print("Fractional exponent below 7/10")

if __name__=="__main__":
    check()
