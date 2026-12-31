"""Rational comparisons and a clock test for the one-sided lift.
Standard library only. --float adds optional illustrations, outside the proof.
"""
from fractions import Fraction as F
import drift_mixing as clock
import sys

if not __debug__:
    raise RuntimeError("Run with assertions")


def atan_bounds(d):
    u=sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(10))
    return u,u+F(1,21*d**21)


def inequalities():
    p,q=F("3.14159"),F("3.14160")
    x,y=atan_bounds(5)
    z,w=atan_bounds(239)
    assert p<16*x-4*w<=16*y-4*z<q
    v=F(1,8)
    base=p/(1+v)-q**3/(6*(3+v))+p**5/(120*(5+v))-q**7/(5040*(7+v))-2/p
    assert F("1.15")**8<p and F("1.15")*base>F("1.04")
    assert v*F("1.04")==F(".13")
    assert 1+2*v+F("2.74")<4 and F("2.74")**8>1000*q
    assert F("2.38")**8>1000 and 1+q*F("2.38")<10
    coslow=1-(q/100)**2/2
    assert coslow>F(".99") and q/100/coslow<F(".0315")
    assert 1/(2*10000*coslow)<F(".00006")
    assert F(".0315")*4+F(".00006")*10<F(".13")
    # Transfer from clock size to the deadline on the number of steps.
    assert (1-F(1,101))/50==2*F(1,101)
    print("Machin, sine integral, Fourier domination and rate checks passed")


def rational_clocks():
    # For an independent check of rounding and normalization, use an
    # exponential on the half-line with mesh log 2. Positive rounded
    # indices conditional on nonzero have masses 2^(-j), j=1,2,...
    for b in [2,3,4]:
        S,_=clock.clock(b)
        n=b*b
        L=n-1
        J=clock.uniform(n)
        P=clock.scale(J,F(1,2**(L-1)))
        for j in range(1,L):
            P=clock.add(P,clock.power(S,j),F(1,2**j))
        assert clock.doubly(P)
        assert clock.power(P,L)==J and clock.power(P,L-1)!=J
        # The geometric series identity tests the infinite tail exactly.
        assert clock.add(clock.scale(P,2),clock.mul(S,P),-1)==S
        print("Geometric clock, states and exact mixing index",n,L)


def illustrate():
    import math
    import cmath
    pi=math.pi
    g=.633545252
    k=.5+math.asin(g)/pi
    print("Approximate exponents",k,2*k/(2+k))
    # Half mass each at zero and pi/2. The lift must interpolate its integer
    # moments. Use logarithmically small offsets in the fractional frequency.
    t=pi/2
    worst=0.
    for j in range(-5,6):
        for phi in [0.,1.,-1.,pi]+[sgn*10.**(-m) for m in range(1,301) for sgn in [-1,1]]:
            base=complex(2*math.sin(phi/2)**2,math.sin(phi))
            q=cmath.exp(-1j*(j+phi/(2*pi))*t-1.e4*(t**.125)*(base**.02))
            worst=max(worst,abs(1-(1+q)/2))
            if phi==0:
                assert abs(q-(-1j)**j)<1.e-12
    assert worst<1+1.e-12
    print("Illustrative two-atom maximum modulus",worst)
    # Check the Möbius rotation at points of the cut disk.
    a=math.sqrt(1-g*g)
    corner=complex(a,g)
    other=complex(-a,g)
    worst=0.
    for i in range(101):
        for j in range(-100,101):
            z=complex(i/100,j*g/100)
            if abs(z)>=1:
                continue
            w=(corner-z)/(z-other)
            expected=-a*(1-abs(z)**2)/abs(z-other)**2
            diff=(cmath.exp(-1j*pi*k)*w).imag-expected
            worst=max(worst,abs(diff))
            assert w.imag>=-1.e-13 and expected<=0
    assert worst<3.e-15
    print("Sampled rotated imaginary-part identity, maximum error",worst)


if __name__=="__main__":
    inequalities()
    rational_clocks()
    if "--float" in sys.argv:
        illustrate()
