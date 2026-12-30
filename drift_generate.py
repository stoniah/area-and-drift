"""Regenerate the proposed integer data. The integer checkers verify the result separately."""
import gzip
import sys
import numpy as np
from drift_fft import solve

def generate(filename,n=131072):
    # Proposal is allowed to be inaccurate, as it is checked separately.
    p,v,x,stats=solve(n,tau=180.,it=9500,tol=4e-12)
    print("approximate bounds",stats[:2],flush=True)
    with gzip.GzipFile(filename=filename,mode="wb",mtime=0) as g:
        g.write((str(n)+"\n").encode())
        for j in range(1,n):
            u=max(0,int(np.floor(1e20*p[j])))
            a,b=(round(1e20*t) for t in (v[j].real,v[j].imag))
            g.write(("%d %d %d\n"%(u,a,b)).encode())

if __name__=="__main__":generate(sys.argv[1] if len(sys.argv)>1 else "regenerated.txt.gz")
