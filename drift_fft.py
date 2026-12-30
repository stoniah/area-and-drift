"""Floating-point proposals for the finite primal and dual problems.
Real weights, *negative* Fourier sign in this module.
"""
import numpy as np


def simplex(x):
    v=np.sort(x)[::-1]
    h=((np.cumsum(v)-1)/np.arange(1,x.size+1)).max()
    return np.maximum(x-h,0)


def scores(p,v,f):
    n=p.size
    z=np.fft.fft(p)
    raw=f@p
    norm=max(1.,np.max(abs(1-z)))
    lower=raw/norm
    g=v.real.sum()-np.fft.ifft(v).real*n
    offset=(f-g).max()
    upper=abs(v).sum()+max(0.,offset)
    return lower,upper,raw,norm,offset


def solve(n,tau=.3,it=15000,relax=1.7,tol=1.e-11,report=False,start=None):
    f=np.sin(2*np.pi*np.arange(n)/n)
    x=np.zeros(n,complex) if start is None else start.copy()
    x[0]=1
    for i in range(it):
        a=1+(x-1)/np.maximum(abs(x-1),1)
        p=simplex((n*np.fft.ifft(2*a-x).real+tau*f)/n)
        if i in (0,10,20,50,100,200,500,1000,it-1) or i%1000==0:
            v=(a-x)/tau
            l,u,s,r,d=scores(p,v,f)
            if report:print(i,l,u,u-l,r-1,d,flush=True)
            if u-l<tol:break
        x+=relax*(np.fft.fft(p)-a)
        x[0]=1.
    v=(v+np.roll(v[::-1].conj(),1))/2
    return p,v,x,scores(p,v,f)
