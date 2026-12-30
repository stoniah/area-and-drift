"""Stress the spectral trace bound independently in ordinary coordinates.
Synthetic real vectors only. NumPy 2.2.5. This is floating-point evidence.
"""
import numpy as np
from itertools import combinations

pairs=list(combinations(range(4),2))
rng=np.random.default_rng(349123)
I=np.eye(4)

def skew(t):
    out=np.zeros((4,4))
    for value,(i,j) in zip(t,pairs):
        out[i,j],out[j,i]=value,-value
    return out

def projection(D,t):
    # Directly pair each elementary first variation with the area gradient.
    T=skew(t)
    Z=skew(D @ t)
    return T @ Z.T/(t @ D @ t)

def direction():
    u=rng.normal(size=3)
    return u/np.linalg.norm(u)

def normal_form(D):
    eig,V=np.linalg.eigh(D)
    root=(V*np.sqrt(eig)) @ V.T
    star=np.diag([1,-1,1,1,-1,1])[:,::-1]
    ev,U=np.linalg.eigh(root @ star @ root)
    order=[3,4,5,2,1,0]
    scale=np.abs(ev[order])
    M=np.linalg.solve(root,U[:,order]*np.sqrt(scale))
    J=np.r_[np.ones(3),-np.ones(3)]
    assert np.max(abs(M.T @ star @ M-np.diag(J)))<2e-10
    return M,J,scale/(scale[0]+scale[3])

def test(D):
    M,J,d=normal_form(D)
    passes=max(d[2]-d[0],d[5]-d[3])<=1+1e-10
    lo=10.
    for i in range(28):
        x=np.r_[direction(),direction()]
        s=np.r_[direction(),direction()]
        if i<2:
            x=np.eye(6)[2]+np.eye(6)[3] if i==0 else np.eye(6)[0]+np.eye(6)[5]
        T,S=projection(D,M @ x),projection(D,M @ s)
        assert np.max(abs(T @ T-T))<1e-9
        H=d-J*((x*d*d*J) @ x)/(2*((x*d) @ x))
        y=H*x
        w=s-(y @ s)/(y @ x)*x
        cross=(w @ (J*x))*(w @ (H*J*y))/(y @ x)
        predicted=((H*w) @ w+cross)/((H*s) @ s)
        direct=np.trace(S @ (I-T))
        assert abs(predicted-direct)<2e-9
        if passes:
            assert H.min()>-1e-10
            assert np.max(np.abs(x[H<1e-11]),initial=0)<1e-5
            B=(x*x/np.where(H<1e-11,np.inf,H)).sum()
            C=(x*x*H**3).sum()
            assert 4*B*C<=27*(y @ x)**2+1e-8
            rho=(w*H) @ w/((s*H) @ s)
            assert direct+1e-9>=(3-np.sqrt(27/4))*rho/2
            lo=min(lo,direct/rho)
    return passes,lo

def bs(e):
    v=np.eye(6)[0]+np.eye(6)[-1]
    return e*np.eye(6)+np.outer(v,v)

def check():
    lo=10.
    passes=0
    costs=[bs(e) for e in (.1,.9,.999,1,1.001,2,5)]
    for _ in range(256):
        U,_=np.linalg.qr(rng.normal(size=(6,6)))
        costs.append((U*np.exp(rng.uniform(-1,1,6)*rng.uniform(.1,2.4))) @ U.T)
    for D in costs:
        flag,ratio=test(D)
        passes+=int(flag)
        lo=min(lo,ratio)
    for e in (.9,1.,1.1):
        D=bs(e)
        t=np.eye(6)[0]
        T=projection(D,t)
        for h in (.2,.1,.05):
            s=np.array([1.,0.,-h,-h,0.,-h*h])
            a=np.trace(projection(D,s) @ (I-T))
            exact=2*((e-1)*h**2+(1+e)*h**4)/(s @ D @ s)
            assert abs(a-exact)<1e-10
            if e<1:assert a<0
            else:assert a>0
    print("Forms",len(costs),"passing",passes,"pairs",len(costs)*28)
    print("Minimum observed ratio on passing forms",round(lo,6))
    print("Signed trace and quartic boundary checks passed.")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check()
