"""Synthetic tests and finite-grid diagnostics for drift-knots.md. Requires NumPy."""
import gzip
from pathlib import Path
import numpy as np


def model():
    # Resolve each cell, including the derivative jumps, on a uniform grid.
    n = 13 * 65536
    j = np.arange(n)
    t = j * (2 * np.pi / n)
    gamma = np.pi / 13
    u = (t - np.pi + gamma) % (2 * gamma) - gamma
    p = np.cos(t) + np.cos(2*t)/3 + np.cos(u) - np.cos(2*u)/3
    coeff = np.fft.rfft(p) / n
    assert np.max(np.abs(p[np.abs(t-np.pi) < gamma])) < 2e-14
    assert abs(coeff[0] - np.sinc(1/13)*(1-np.cos(gamma)/3)) < 1.e-9
    assert abs(coeff[1]-.5) < 1e-14 and abs(coeff[2]-1/6) < 1e-14
    k = np.arange(13, n//2 + 1, 13)
    ref = np.sinc(1/13)*(4*np.cos(gamma)/(3*(k**2-4)) - 1/(k**2-1))
    # Sampled coefficients include aliases of higher modes.
    err = max(abs(coeff[k]-ref))
    assert np.min(ref) > 0 and err < 1.e-9
    assert max(abs(coeff[3:][np.arange(3,n//2+1)%13 != 0])) < 2e-14
    print("Model high-mode absolute aliasing and roundoff", format(err,".3g"))


def envelope():
    # Exhaust all binary periodic supports of periods up to 17.
    # Average one odd step per period is measured cyclically.
    passed = []
    for q in range(1,18):
        for bits in range(1,1<<q,2):  # rotate a positive entry to zero
            loc = [j for j in range(q) if bits & (1<<j)]
            gaps = [b-a for a,b in zip(loc,loc[1:]+[q])]
            odd = [d for d in gaps if d%2]
            if odd and min(odd) >= 11 and 100*len(odd) < 9*q:
                passed.append((q,loc))
    assert min(q for q,_ in passed) == 13
    assert [loc for q,loc in passed if q==13] == [[0],[0,2],[0,11]]
    print("Cyclic supports passing spacing and count tests through 17",len(passed))


def grid():
    path = Path(__file__).with_name("drift-witness.txt.gz")
    with gzip.open(path,"rt") as f:
        n = int(next(f))
        raw = [int(s.split()[0]) for s in f]
    p = np.array([10**20-sum(raw)]+raw, dtype=float)/1e20
    assert n == len(p) == 131072
    last = max(np.flatnonzero(p))
    gap = n//2-last
    assert gap > 0
    # Density with respect to normalized arc measure, with a trapezoid at zero.
    f = n*p
    f[0] *= 2
    print("Grid endpoint index and estimated gap to pi",last,gap)
    peaks = []
    for h in (8,64,256):
        z = (2*f - np.roll(f,h)-np.roll(f,-h)) * (n/(2*np.pi*h))
        z[:h] = 0
        out = []
        for j in np.argsort(-abs(z[:n//2])):
            if not any(abs(j-k) <= 2*h for k in out):
                out.append(int(j))
            if len(out)==12:
                break
        peaks.append(sorted(out))
        print("Step",h,"locations of 12 largest separated slope contrasts")
        print(" ".join(f"{j}:{z[j]:+.3f}" for j in peaks[-1]))
    for a,b in zip(peaks,peaks[1:]):
        print("Maximum change in ordered peak index",max(abs(j-k) for j,k in zip(a,b)))
    print("Comparison with even gap multiples from either end")
    print("Index   nearest predicted node   difference")
    pred = [e+2*k*gap for e in (0,last) for k in range(-12,13)]
    for j in peaks[1]:
        k = min(pred,key=lambda x: abs(x-j))
        print(j,k,j-k)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    model()
    envelope()
    grid()
