"""Independent grid solves and a finite interpolation check. Exploratory, NumPy."""
import gzip
from pathlib import Path
import numpy as np
from drift_fft import solve


def load(n):
    if n==131072:
        with gzip.open(Path(__file__).with_name("drift-witness.txt.gz"),"rt") as f:
            assert int(next(f))==n
            data=[tuple(map(int,line.split())) for line in f]
        remaining=10**20-sum(r[0] for r in data)
        p,x,y=np.asarray([(remaining,0,0)]+data,dtype=float).T/1e20
        return p,x+1j*y
    p,v,_,stats = solve(n,tau=.0014*n,it=8500,tol=5.e-12)
    print("Solver diagnostic gap",format(float(stats[1]-stats[0]),".3g"))
    return p,v


def finite(p,v,N,P):
    # This interpolation identity is algebraic. Impose exact grid supports,
    # including zeroing the dual residual inside the putative contact arc.
    n=len(p)
    h=2*np.pi/n
    angles=h*np.arange(n)
    f=np.fft.fft(p)
    au=abs(v)*(1-f.real)
    ab=abs(v)*(-f.imag)
    A=au.sum()-n*np.fft.ifft(au).real
    D=np.sin(angles)-n*np.fft.ifft(ab).imag
    J=2*D[n//2-1]/(n*h*h)
    E=A-D
    print("Max raw contact residual",format(abs(E[:N+1]).max(),".3g"))
    E[:N+1]=0
    E[n//2+1:]=E[n//2-1:0:-1]
    Ec=np.roll(E,n//2)
    k=np.arange(n)
    F=J-(2*np.sin(np.pi*k/n)/h)**2*np.fft.fft(Ec).real/n
    hsample=-((-1.)**k)*P*F
    zeta=(k-n//2)*h
    def at(z):
        f=np.dot(np.exp(-1j*angles[:N+1]*z),p[:N+1])
        g=np.dot(np.exp(1j*angles[:N+1]*z),p[:N+1])
        pz=1-(1-f)*(1-g)
        fz=J-(2*np.sin(np.pi*z/n)/h)**2*np.dot(E,np.exp(-1j*z*zeta))/n
        lhs=-np.pi*pz*fz/np.sin(np.pi*z)
        rhs=(np.pi/n)*np.sum(hsample/np.tan(np.pi*(z-k)/n))
        return abs(lhs-rhs)
    err=max(at(z) for z in (.3j,1.5+1j,3.8,11.25,44.1+.2j))
    print("Periodic partial fraction maximum absolute discrepancy",format(err,".3g"))
    assert err<1.e-7
    # Compare the sign of residues at conspicuously positive samples.
    mask=(P>1.e-8)&(k>0)&(k<n//2)
    print("Resolved positive orders, negative residues among them",int(mask.sum()),
          int((hsample[mask]<0).sum()))


def check(n):
    print("Grid",n)
    p,v=load(n)
    N=int(np.flatnonzero(p>1.e-10)[-1])
    assert N<n//2 and abs(p[N+1:]).sum()<1.e-8
    p[N+1:]=0
    p[0]+=1-p.sum()
    P=1-abs(1-np.fft.fft(p))**2
    finite(p,v,N,P)
    slack=n*np.fft.ifft(P).real
    print("Estimated endpoint / pi",2*N/n,"smallest slack density",format(slack.min(),".3g"))
    # Scaled second differences for the j=1 corner prediction. Compare
    # their signs and relative sizes at folded multiples of the last node.
    M=np.arange(1,11)
    idx=M*N%n
    step=max(8,int(np.sqrt(n)))
    diff=2*slack-np.roll(slack,step)-np.roll(slack,-step)
    ratio=(-1.)**M*diff[idx]/diff[0]
    print("Signed slope ratios"," ".join(f"{r:.4f}" for r in ratio))
    print("Cosine comparison"," ".join(f"{r:.4f}" for r in np.cos(M*np.pi*(1-2*N/n))))
    # Discrete version of the positive spectral weight. Negative residuals
    # from approximate disk feasibility are left intact and reported.
    k=np.fft.fftfreq(n,1/n)
    y=np.sqrt(n)
    weights=P*k**2/(y*y+k**2)
    V=np.fft.ifft(weights).real
    print("Negative weights / total",format(-weights[weights<0].sum()/weights.sum(),".3g"))
    print("Signed spectral ratios"," ".join(f"{r:.4f}" for r in ((-1.)**M*V[idx]/V[0])))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for n in (1024,4096,16384,131072):
        check(n)
