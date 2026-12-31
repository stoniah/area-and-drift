"""Independent finite transforms and sampled signed reflection tests.
Python 3.11+, NumPy 2.2.5. No optimization is needed for either test.
"""
import numpy as np


def grid(n):
    assert n % 2 == 0 and n >= 4
    top = 2/n/np.tan(np.pi/n)
    c = (1-np.sqrt(1-top**2))/2
    v = np.zeros(n)
    v[1:n//2] = 2/n
    v[0], v[n//2] = 1/n+c, 1/n-c
    f = np.fft.fft(v)
    assert abs(sum(v)-1) < 1e-14
    assert np.max(abs(1-f)) < 1+1e-13
    assert np.max(abs(f[2::2])) < 1e-13
    assert abs(-f[1].imag-top) < 1e-14
    odd = np.arange(1, n, 2)
    assert np.max(abs(f[odd].real-2*c)) < 1e-12
    assert np.max(abs(f[odd].imag+2/n/np.tan(np.pi*odd/n))) < 1e-11
    print("grid", n, "height", "%.10f" % top, "budget", "%.10f" % max(0, c-1/n))


def reflection(d):
    m, eta = 2*d, 8*d
    h = np.pi*m
    H = 2/np.pi
    b = (1-np.sqrt(1-H**2))/2-d
    j = np.arange(1, 100001)
    sign = np.where(j % 2, -1, 1)
    # Transform of a uniform interval by midpoint and width.
    def uniform(mid, width):
        return np.exp(-1j*mid*j)*np.sinc(j*width/(2*np.pi))

    moment = ((1-m)*uniform((np.pi-h)/2, np.pi-h) +
              m*(1-eta)*uniform(h/2, h) + m*eta + b*(1-sign))
    assert np.max(abs(1-moment)) < 1+2e-11
    loss = H+moment[0].imag
    assert d**3/64 < loss <= 16*np.pi*d**3+1e-15
    print("distance", d, "deficit/d^3", "%.6f" % (loss/d**3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for N in [4, 8, 16, 64, 128, 256, 512]:
        grid(N)
    for distance in [.01, .005, .002, .001]:
        reflection(distance)
