"""Check the sine recurrence against direct conjugation at high precision.

Tests finite cases without deciding an infinite family by approximation.
Optional dependency mpmath 1.3.0.
"""
from math import gcd
from mpmath import mp

mp.dps = 95


def test(n, k):
    h = mp.pi/n
    u = k if k % 2 else k+n
    assert gcd(u, 2*n) == 1
    cos = [mp.cos(2*h*r) for r in range(n)]
    roots = [cos[(u*(l*n//k)) % n] for l in range(1, k)]
    w = [None]*n
    for j in range(n):
        r = (k*j) % n
        w[r] = mp.fprod((cos[(u*j) % n]-root)/(1-root) for root in roots)
    for r in range(1, k):
        assert abs(w[r]) < mp.mpf("1e-70") and abs(w[n-r]) < mp.mpf("1e-70")
    T = mp.fsum(w)
    if k % 2 == 0:
        assert T < 0
        return
    L = mp.fsum(w[r]*mp.sin(k*r*h) for r in range(n))
    W = [w[r]*mp.sin(r*h) for r in range(n)]
    A = [mp.fsum(W[r]*cos[(j*r) % n] for r in range(n)) for j in range(n//2+1)]
    tol = A[0]*mp.mpf("1e-76")
    for j in range(n//2):
        check = A[j+1]*mp.sin((k+j+mp.mpf(".5"))*h) + A[j]*mp.sin((k-j-mp.mpf(".5"))*h)
        assert abs(check) < tol
    assert abs(L-A[0]-2*mp.fsum(A[1:k//2+1])) < tol
    assert 2*T-1 < 5*A[0] < L**2
    if k >= 7:
        assert abs(L) >= 2*abs(A[k//2+1])/3


if __name__ == "__main__":
    count = 0
    for k in range(2, 19):
        for n in range(4*k+1, 5*k):
            if gcd(n,k) == 1:
                test(n,k)
                count += 1
    print(count, "reduced fractions passed conjugation and recurrence checks")
