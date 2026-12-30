"""Column and constraint generation for the disk LP on a uniform grid."""
import numpy as np
from scipy.optimize import linprog


def tangent(n,M=.8,maxiter=300,eps=3.e-9,relax=0,precision=1.e-9):
    nodes=np.arange(n)*2*np.pi/n
    f=np.sin(nodes)
    L=n//2
    idx=np.unique(np.r_[0,np.rint(n*np.arange(1,5)/10),np.arange(n//7,n//2,n//30)]).astype(int)
    k=np.arange(1,min(10,L+1))
    k=k[k!=relax]
    w=np.ones(len(k),complex)
    for it in range(maxiter):
        F=np.exp(-1j*np.outer(k,nodes[idx]))
        A=np.real(w.conj()[:,None]*(1-F))
        res=linprog(-f[idx],A,np.ones(len(A)),np.ones((1,len(idx))),[M],
                    bounds=(0,None),method='highs-ds',
                    options=dict(primal_feasibility_tolerance=precision, dual_feasibility_tolerance=precision))
        if not res.success:raise RuntimeError(res.message)
        p=np.zeros(n)
        p[idx]=res.x
        z=M-np.fft.fft(p)[:L+1]
        viol=abs(z)-1
        if relax:viol[relax]=0
        v=np.zeros(n,complex)
        np.add.at(v,k,-w*res.ineqlin.marginals)
        R=v.real.sum()-np.fft.ifft(v).real*n-f
        h=max(0.,-R.min())
        upper=abs(v).sum()+h*M
        lower=float(f@p)/max(1.,1+viol.max())
        if upper-lower<eps:
            break
        new=np.where((R<res.eqlin.marginals[0]-eps/8)&(R<=np.roll(R,1))&(R<=np.roll(R,-1)))[0]
        if len(new)>20:new=new[np.argsort(R[new])[:20]]
        idx=np.unique(np.r_[idx,new])
        bad=np.where(viol>eps/8)[0]
        if len(bad)>12:bad=bad[np.argsort(-viol[bad])[:12]]
        w=np.r_[w,z[bad]/abs(z[bad])]
        k=np.r_[k,bad]
    return p,v[:L+1],h,z,upper,lower,it



from pathlib import Path
import sys
from disk_active import S,KNOTS,LINES,TARGETS

def write(path,propose):
    rows=[]
    for i in LINES:
        v=propose(0,i)
        for k,t in enumerate(v):
            a,b=round(S*t.real),round(S*t.imag)
            if a or b: rows.append(f"0 {i} {k} {a} {b}")
    for r in TARGETS:
        for i in KNOTS:
            p=propose(r,min(i,950))
            nums=[int(S*max(x,0)) for x in p]
            j=int(np.argmax(nums))
            nums[j]-=max(0,sum(nums)-S*i//1000)
            for k,t in enumerate(nums):
                if t: rows.append(f"{r} {i} {k} {t}")
    Path(path).write_text("\n".join(rows)+"\n")


def generate(r,i):
    n=200 if r in (0,1) else 120
    precision=1.e-10 if r in (0,1) else 1.e-9
    eps=9.e-9 if r==0 or (r==1 and i!=850) else 1.e-6
    p,v,*_=tangent(n,i/1000,maxiter=96,eps=eps,relax=r,precision=precision)
    return p if r else v


if __name__=="__main__":
    from disk_active import check
    dest=Path(sys.argv[1])
    if dest.exists():
        raise FileExistsError(dest)
    write(dest,generate)
    check(dest)
