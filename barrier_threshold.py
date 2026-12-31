"""Finite diagnostics for the projected barrier threshold and the elliptic construction."""
from itertools import combinations
from math import erfc,exp,sqrt,pi
import numpy as np
from numpy.polynomial.legendre import leggauss


def mean_scaled(k,n):
    # k^2 times the expectation of the minimum. Integrate in t=k*sqrt(u),
    # and r=cos(theta)^2, with angular weight cos(theta)^(k-1).
    z,w = leggauss(n)
    t = k*(1+z)/2
    theta = pi*(1+z)/4
    a = w*np.cos(theta)**(k-1)
    u = (t/k)**2
    kernel = (1+u[:,None]/np.tan(theta)**2)**(-k/2)
    return (w*k*t*(1-u)**(k*k/2)) @ kernel @ a / a.sum()


def integral(rng):
    M = 2*(1-sqrt(pi/2)*exp(.5)*erfc(1/sqrt(2)))
    print("Limiting mean and operator constant",format(M,".10f"),format(2*sqrt(M),".10f"))
    for k in (2,3,4,8,16,32,64):
        estimate = mean_scaled(k,300)
        err = abs(estimate-mean_scaled(k,180))
        assert err < 2.e-8, (k,err)
        m = estimate/k**2
        if k==2:
            assert abs(m-(1-pi**2/16)/2)<1.e-10
        radius = sqrt(1/(1-2*m)**2-1)
        msg = f"k {k:2}  scaled mean {estimate:.8f}  scaled radius {k*radius:.8f}"
        if k<=16:
            g = rng.standard_normal((8000,2*k,k))
            frame = np.linalg.qr(g)[0]
            vals = (k*np.linalg.svd(frame[:,:k,:],compute_uv=False)[:,-1])**2
            error = abs(vals.mean()-estimate)
            se = vals.std(ddof=1)/sqrt(len(vals))
            assert error < 6*se
            msg += f"  sampled mean {vals.mean():.5f}  standard error {se:.5f}"
        print(msg)


def correction(rng,k):
    # Test the correction operator and spherical identities on a finite tight
    # frame. Artificial small residuals exercise the linear right inverse.
    n = 2*k
    s = 5/k
    N = 14*n*n
    O = np.linalg.qr(rng.standard_normal((N,n,n)))[0]
    O *= rng.choice([-1.,1.],size=(N,1,n))
    P = O[:,:,:k] @ (O[:,:,:k]+s*O[:,:,k:]).transpose(0,2,1)
    cov = P.reshape(N,-1).T @ P.reshape(N,-1)/N
    D = np.linalg.eigvalsh(cov)
    assert D[0]>0
    # Use four bases of a *single* k-plane.
    E = O[5,:,:k]
    x = np.concatenate([np.linalg.qr(rng.standard_normal((k,k)))[0] @ E.T
                        for _ in range(4)])
    assert np.linalg.norm(x.T @ x/len(x)-E @ E.T/k)<1e-12
    b = rng.standard_normal(x.shape)*1.e-7
    H0 = -b[:,:,None]*x[:,None,:]
    H = H0-k/(k-1)*H0.mean(axis=0) @ (np.eye(n)-x[:,:,None]*x[:,None,:])
    assert np.linalg.norm(H.mean(axis=0)) < 1e-17
    correction = P.reshape(N,-1) @ np.linalg.solve(cov,H.reshape(len(x),-1).T)
    assert abs(correction).max()<.01 and abs(correction.mean(axis=1)).max()<1.e-14
    residual = np.einsum("ij,iab,jb->ja",correction,P,x,optimize=True)/N+b
    assert abs(residual).max()<1.e-16
    print("Correction",k,"largest residual",format(abs(residual).max(),".3g"))


def wedge(A):
    return np.linalg.det(A[list(combinations(range(A.shape[0]),A.shape[1])),:])


def chart(rng,k):
    V = rng.standard_normal((k,k))/(5*k)
    X = np.vstack((np.eye(k),V))
    Q = X @ np.linalg.solve(X.T @ X,X.T)
    C = rng.standard_normal(Q.shape)/(40*k)
    C += C.T
    K = 2*Q @ C @ (np.eye(2*k)-Q)
    P = Q + K
    H = (K.T @ X)[k:]
    A = np.eye(k)-V.T @ H
    Y = (np.eye(2*k)+K.T) @ X
    y = wedge(Y)/np.linalg.norm(wedge(X))
    graph = np.vstack((np.eye(k),(V+H) @ np.linalg.inv(A)))
    candidate = np.linalg.det(A)*wedge(graph)/np.linalg.norm(wedge(X))
    assert np.linalg.norm(candidate-y)<1.e-12
    assert abs(wedge(X) @ y/np.linalg.norm(wedge(X))-1)<1.e-12
    assert np.linalg.norm(P @ P-P)<1.e-12
    # Independent first variations through volume times exp(tr(C Q)).
    def energy(B):
        T = B @ np.linalg.solve(B.T @ B,B.T)
        return np.linalg.norm(wedge(B))*np.exp(np.sum(C*T))
    L = rng.standard_normal(Q.shape)
    t = 1.e-6
    I = np.eye(2*k)
    derivative = (energy((I+t*L) @ X)-energy((I-t*L) @ X))/(2*t*energy(X))
    assert abs(derivative-np.trace(P @ L))<1.e-7
    print("Chart",k,"wedge error",format(np.linalg.norm(candidate-y),".3g"))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    rng = np.random.default_rng(907812)
    integral(rng)
    for k in (2,3,4,5):
        correction(rng,k)
        chart(rng,k)
