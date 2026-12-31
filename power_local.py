"""Synthetic tests of the fourth order trace expansion. Requires mpmath 1.3.0."""
from random import Random
import mpmath as mp
mp.mp.dps = 95
p0 = mp.findroot(lambda x: 2**(1-x/2)-2*x+1, 1.17)
a = p0-1
k = 1+2*a
jet = (8*a/3)*(2-k+6*a+a**2*(4+k))/(4*(1+k)**2)


def coords(w):
    x,c,d,e = w
    x += mp.mpf('.5')
    return [mp.sqrt(z)*mp.exp(s*t)*(-1 if i==2 and s<0 else 1)
            for i,(z,t) in enumerate([(x,c),(1-x,d),(1,e)]) for s in (1,-1)]


def unit(x,p):
    z = mp.fsum(abs(t)**p for t in x)**(1/p)
    return [t/z for t in x]


def gap(t,u,p):
    t,u = unit(t,p),unit(u,p)
    def grad(x):
        return [mp.sign(v)*abs(v)**(p-1) for v in x]
    def swap(x):
        return [x[i^1] for i in range(6)]
    g,h = grad(t),grad(u)
    return 1-mp.fdot(g,u)*mp.fdot(h,t)+mp.fdot(t,swap(u))*mp.fdot(g,swap(h))


def run():
    rng = Random(55107)
    print("p0",mp.nstr(p0,21),"quartic coefficient",mp.nstr(jet,21))
    print("r centered_gap/r^4 below_threshold_gap/r^2 min_perturbed_gap/scale")
    for j in (2,4,8,14):
        r = mp.mpf(10)**(-j)
        t,u = (coords([0,0,0,s*r]) for s in (1,-1))
        observed = gap(t,u,p0)/r**4
        low = gap(t,u,p0-mp.mpf('.001'))/r**2
        assert abs(observed-jet)<r*r and low<0
        ratios = []
        for i in range(150):
            mid = [r*rng.randint(-10,10)/10 for _ in range(4)]
            direction = [r*rng.randint(-10,10)/10 for _ in range(3)]+[mp.mpf(1)]
            t,u = (coords([x+s*r*y for x,y in zip(mid,direction)]) for s in (1,-1))
            p = p0+r*r*(i%3)
            scale = r*r*(p-p0+r*r+mp.fdot(mid,mid))
            ratios.append(gap(t,u,p)/scale)
        assert min(ratios)>0
        print(*(mp.nstr(v,17) for v in [r,observed,low,min(ratios)]))


if __name__=="__main__":
    run()
