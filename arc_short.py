"""One 80-node lower witness. No external files or dependencies."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions")

p = [533253,495870,459662,409350,352671,310919,275945,240577,
     222117,220822,220189,225066,241442,254624,260531,267837,
     270468,263274,255758,248661,237844,231990,233525,234952,
     241552,256679,267321,272442,280359,279055,260030,237854,
     212198,169433,123130,88367,52006,15263]
Q = 10**12
D = 10000020
lo = F(63325,100000)
assert min(p)>0 and sum(p)<D


def atan(q,m):
    return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(m))


pi = F(3141592653589793,10**15)
assert pi < 16*atan(5,14)-4*atan(239,5)
assert 16*atan(5,15)-4*atan(239,4) < pi+F(1,10**15)
assert 2*F(2**30,factorial(30))+F(1,10**15)<F(1,Q)
assert pi>F("3.14159") and pi+F(1,10**15)<F("3.14160")
assert lo**2>1-(1-F(".226"))**2
assert 3*(2-pi*lo)/2<F(".1261")**2


def root(i):
    quadrant,k = divmod(i%80,20)
    x = k*pi/40
    r = [sum((-1)**(j//2)*x**j/factorial(j) for j in range(a,30,2))
         for a in range(2)]
    u,v = (int(t*Q) for t in r)
    for _ in range(quadrant):
        u,v = -v,u
    return u,v


r = [root(i) for i in range(80)]
for k in range(1,41):
    x = sum(w*(Q-r[k*j%80][0]) for j,w in enumerate(p,1))
    y = sum(w*r[k*j%80][1] for j,w in enumerate(p,1))
    assert x*x+y*y <= (D*(Q-4))**2
    if k==1:
        assert y-4*D > lo*D*Q
        print("First sine moment lower in billionths",(y-4*D)*10**9//(D*Q))
print("All 40 disks checked")
