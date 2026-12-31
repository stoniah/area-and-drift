"""Recheck the same subdivision with fractions and independent endpoint powers.

The original program supplies the boxes. This program recomputes the bound
on every retained box, checks coverage by volume and an explicit bisection
tree, and uses no floating-point comparison for acceptance.
"""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
import orthant_boxes as mesh

if not __debug__:
    raise RuntimeError("Run with assertions")

UNIT=10**14
K=F(267,200)
leaves=set()
tested=0


@lru_cache(None)
def power_bounds(x,a):
    # Floating guess, then walk to exact bracketing inequalities.
    j,k=a.numerator,a.denominator
    guess=int(float(x)**float(a)*UNIT)
    target=UNIT**k*x.numerator**j
    scale=x.denominator**j
    while guess**k*scale>target:
        guess-=1
    while (guess+1)**k*scale<=target:
        guess+=1
    assert guess>=0
    return F(guess,UNIT),F(guess+1,UNIT)


def lowroot(z):
    assert z>=0
    return F(isqrt(z.numerator*UNIT**2//z.denominator),UNIT)


def highroot(z):
    return lowroot(z)+F(1,UNIT)


def bounds(u,v,a,b):
    # Interval for mean power A and slope D.
    pp=power_bounds(1+v,a)[0]
    pm=power_bounds(1-v,a)[0]
    aa=max((pp+power_bounds(1-v,b)[0])/2,1-(1-(pp+pm)/2)*b/a)
    ab=min(1,(power_bounds(1+u,b)[1]+power_bounds(1-u,a)[1])/2)
    da=max(a,(power_bounds(1+u,a)[0]-power_bounds(1-u,a)[1])/(2*u)) if u else a
    db=(power_bounds(1+v,b)[1]-power_bounds(1-v,b)[0])/(2*v) if v else b
    return aa,ab,da,db


def floor_for_band(k,c,q,l,h):
    def line(y):
        return k/y+c*max(0,y-q) if y else (0 if not k else 100)
    choices=[line(l),line(h)]
    if l<q<h:
        choices.append(line(q))
    if max(q,l)**2*c<=k<=h**2*c:
        choices.append(2*lowroot(k*c)-q*c)
    return min(choices)


def recheck(box):
    global tested
    assert box not in leaves
    leaves.add(box)
    l,r,m,s=[F(i,mesh.D) for i in box[:4]]
    if m>r:
        return
    l,s=max(m,l),min(s,r)
    a,b=[F(i,mesh.Q) for i in box[4:]]
    P,U,X,W=bounds(l,r,a,b)
    R,V,Y,T=bounds(m,s,a,b)
    h=lowroot(P*R)
    d=lowroot(X*Y)
    delta=max((l-m)*lowroot(R*X),l*lowroot(R*X)-s*highroot(U*T))
    mass=l*m*(d-a)+delta**2/(4*(1+K))
    gain=min(floor_for_band(mass,a*(1-a)*f/2,r*s,F(t,4),F(t+1,4))
             for t,f in enumerate((1,F(7,6),F(7,5),F(17,10))))
    for cost,budget in [(P*R+l*m*X*Y,a+gain),(P*R-r*s*W*T,a+gain+2*a*l*m)]:
        room=cost+2*h*budget
        if budget<=K/7:
            assert room>K**2-2*K*budget
        else:
            assert room>0 and (room*7/(5*K*K))**5>(K/(7*budget))**2
    tested+=1


def coverage(box):
    if box in leaves:
        leaves.remove(box)
        return
    l,r,m,s,i,j=box
    weights=[F(r-l,mesh.D)**3/F(mesh.D-l,mesh.D)**2 if r-l>1 else 0,
             F(s-m,mesh.D)**3/F(mesh.D-m,mesh.D)**2 if s-m>1 else 0,
             F(7*(j-i),mesh.Q)**3 if j-i>1 else 0]
    # The first subdivision rounds the importance of the two spatial
    # directions down in cubed fixed-point units.
    weights=[int(x*mesh.D**3) for x in weights]
    assert max(weights)>0
    k=2*weights.index(max(weights))
    mid=(box[k]+box[k+1])//2
    coverage(box[:k]+(mid,)+box[k+1:])
    coverage(box[:k+1]+(mid,)+box[k+2:])


if __name__=="__main__":
    mesh.certify(recheck)
    assert sum((r-l)*(s-m)*(j-i) for l,r,m,s,i,j in leaves)==5*mesh.D**2*(410-171)//8
    coverage((3*mesh.D//8,mesh.D,0,mesh.D,171,410))
    assert not leaves
    print("Rational recheck passed for both signs on",tested,"nonempty leaves.")
    print("Bisection coverage and volume passed.")
