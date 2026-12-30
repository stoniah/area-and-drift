"""Independent checks for the quartic projection Hessian.
NumPy 2.2.5. Synthetic tests only.
"""
import numpy as np


def det(u,v):
    return u[...,0]*v[...,1]-u[...,1]*v[...,0]


def check(theta,w,rng):
    # With theta the argument of a unit row, the probability of that
    # row is its length to the fourth after normalization.
    assert abs(w @ np.exp(2j*theta))<1e-13
    theta=theta-np.angle(w @ np.exp(4j*theta))/4
    z=w @ np.cos(4*theta)
    X=np.stack([np.cos(theta),np.sin(theta)],axis=1)
    Y=np.stack([np.cos(3*theta),np.sin(3*theta)],axis=1)
    T=det(X[:,None],X[None,:])
    W=np.outer(w,w)
    raw=W*T**3
    L=np.stack([raw @ X[:,1],-raw @ X[:,0]])
    L=np.linalg.solve(L @ X,L)
    V=rng.normal(size=X.shape)
    V-=X @ (L @ V)
    M=V.T @ (w[:,None]*X)
    N=V.T @ (w[:,None]*Y)
    assert np.linalg.norm(M+z/3*N @ np.diag([1.,-1.]))<1e-13
    t=(N[0,0]+N[1,1])/2
    s=(N[1,0]-N[0,1])/2
    b=(N[1,0]+N[0,1])/2
    a=(N[0,0]-N[1,1])/2
    F=det(V[:,None],X[None,:])
    G=det(V[:,None],V[None,:])
    A=(W*T**2*F**2).sum()
    exact=(W*(3*T**2*(F-F.T)**2+2*T**3*G)).sum()/2
    predicted=3*A-.5*(1-z)**2*t*t-.5*(1+z)**2*s*s+(2+2*z*z/3)*a*a+2*b*b
    r=(X*V).sum(1)
    e=X[:,0]*V[:,0]-X[:,1]*V[:,1]
    f=X[:,0]*V[:,1]+X[:,1]*V[:,0]
    assert abs(4*A-w @ (r*r+(1+z)/2*e*e+(1-z)/2*f*f))<2e-13
    assert abs((w*r) @ np.cos(2*theta)-(1-z/3)*t)<1e-13
    assert abs((w*r) @ np.sin(2*theta)+(1+z/3)*s)<1e-13
    assert abs(exact-predicted)<2e-13,(exact,predicted)
    assert exact>=-1.e-13
    return abs(exact-predicted),A,exact


if __name__=="__main__":
    rng=np.random.default_rng(501000)
    out=[]
    for n in range(3,25):
        for j in range(28):
            Q=np.linalg.qr(rng.normal(size=(n,2)))[0]
            w=(Q**2).sum(1)/2
            theta=np.arctan2(Q[:,1],Q[:,0])
            out.append(check(theta,w,rng))
    for h in [0.,1.e-6,.01,.3,.7]:
        theta=np.array([0.,np.pi/2,h,h+np.pi/2])
        out.append(check(theta,np.ones(4)/4,rng))
    print("tests, maximum error",len(out),max(e for e,_,_ in out))
    print("minimum ratio",min(r/A for _,A,r in out if A>1.e-10))
