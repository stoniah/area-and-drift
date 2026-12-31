"""Integer enclosures for the two terms in the hard-edge mean.
Standard library only. Use --float for a separate, optional SciPy estimate.
"""
from fractions import Fraction as F
from math import isqrt
import sys

S = 10**31
R = 2**31
if not __debug__:
    raise RuntimeError("Run without -O")


def up(n, d):
    return -((-n)//d)


def exp_bound(n, d, upper):
    # Bound S exp(-n/d) for 0 <= n/d <= 64.
    m = d*R
    if upper:
        b = S - (S*n)//m + up(S*n*n, 2*m*m)
        for _ in range(31):
            b = up(b*b, S)
        return b
    b = S - up(S*n, m)
    assert b > 0
    for _ in range(31):
        b = b*b//S
    return b


def gamma3(n, d, upper):
    # S times P(3,n/d), by monotonicity at the upper cutoff.
    if n > 64*d:
        if upper:
            return S
        n,d = 64,1
    v = exp_bound(n, d, not upper)*(2*d*d+2*n*d+n*n)
    u = 2*d*d
    return S-(v//u if upper else up(v,u))


def cosine_table(m):
    # Nested half angles. Enclose S*cos(j*pi/m), j=0,...,m.
    vals = [(S,S),(-S,-S)]
    while len(vals)-1 < m:
        row = [(isqrt(S*(S+a)//2),isqrt(S*(S+b)//2)+1) for a,b in vals]
        row[0], row[-1] = (S,S), (0,0)
        vals = row + [(-b,-a) for a,b in reversed(row[:-1])]
    assert len(vals)==m+1
    return vals


def positive(d, upper):
    # Normalize with the same unnormalized half-Gaussian kernel.
    h = 4096
    tail = F(exp_bound(32,1,True),8*S)
    den,num = 0,0
    for i in range(8*h):
        den += exp_bound((i+int(upper))**2, 2*h*h, not upper)
        j = i+int(upper)
        a = max(j*j*d.denominator-h*h*d.numerator,0)
        val = exp_bound((i+int(not upper))**2, 2*h*h, upper)
        b = a+h*h*d.denominator
        num += up(2*a*val,b) if upper else (2*a*val)//b
    return (F(num,h*S)+2*tail*upper)/(F(den,h*S)+tail*(not upper))


def primitive(a,b):
    # lower and upper integers for S * 2(1-x^2)^(3/2)/x^4, x=a/b
    diff = b*b-a*a
    q = isqrt(4*S*S*b*b*diff**3)//(a**4)
    return q,q+1


def negative(d, upper, n=1024, m=512):
    b = 20*n
    a = [n+19*j for j in range(n+1)]
    f = [primitive(i,b) for i in a]
    cs = cosine_table(m)
    angles = [q[1] for q in cs[:-1]] if upper else [q[0] for q in cs[1:]]
    total = 0
    for i in range(n):
        weight = f[i][int(upper)]-f[i+1][int(not upper)]
        assert weight >= 0
        j = a[i+int(upper)]
        if j==b:
            row = m*S
        else:
            c = d.numerator*j*j
            den = d.denominator*(b*b-j*j)*b*S
            row = sum(gamma3(c*(b*S+j*t),den,upper) for t in angles)
        total += weight*row
    left = F(2,3)*d**3*F(1,20)**2/F(19,20)**3
    return F(total,m*S*S)+left*upper


def certificate():
    for d, upper in [(F(48,100),False), (F(49,100),True)]:
        pos = positive(d,upper)
        neg = negative(d,not upper)
        assert (pos < neg) if upper else (pos > neg)
        scale = 10**6
        print("d =",d,"upper" if upper else "lower",
              "bound on signed mean in millionths",
              -((-scale*(pos-neg))//1) if upper else (scale*(pos-neg))//1)


def diagnostic():
    import numpy as np
    from scipy.special import gammainc
    from scipy.integrate import quad
    from scipy.optimize import brentq
    from scipy.special import roots_legendre
    for order in (128,256,512):
        v,w = roots_legendre(order)
        t = np.pi*(1+v[:,None])/4
        x = np.sin(t)
        c = np.cos(np.pi*(v[None,:]+1)/2)

        def mean(d):
            pos = quad(lambda u: 2*np.sqrt(2/np.pi)*np.exp(-u*u/2)*
                       (u*u-d)/(u*u-d+1),np.sqrt(d),np.inf,epsabs=1e-12)[0]
            z = d*x*x*(1+x*c)/(1-x*x)
            neg = w @ (2*(1-x*x)*(4-x*x)/x**5*gammainc(3,z)) @ w*np.pi/8
            return pos-neg

        root = brentq(mean,.48,.49)
        print("Order",order,"root",root,"radius factor",2*np.sqrt(root),
              "mean at 1/2",mean(.5))


if __name__=="__main__":
    if "--float" in sys.argv:
        diagnostic()
    else:
        certificate()
