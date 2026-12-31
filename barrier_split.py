"""Stress split diagnostic. Seeded floating point tests, no continuum inference."""
import numpy as np


def haar(rng, n, count):
    q,r = np.linalg.qr(rng.standard_normal((count,n,n)))
    return q*np.sign(np.diagonal(r,axis1=-2,axis2=-1))[:,None,:]


def rebalance(px,w):
    # px[i,j] = P_i x_j. Correct the six (or two) vector sums, while
    # preserving each row sum by projecting increments onto 1-perp.
    n,m,d = px.shape
    center = np.eye(m)-np.ones((m,m))/m
    gram = np.einsum("ija,ikb->jakb",px,px,optimize=True)/n
    gram *= center[:,None,:,None]
    gram = gram.reshape(m*d,m*d)
    def residual():
        return np.einsum("ij,ija->ja",w,px)/n
    initial = np.max(abs(residual()))
    for _ in range(50):
        b = residual()
        if np.max(abs(b)) < 1.e-12:
            break
        v = np.linalg.solve(gram,b.ravel()).reshape(m,d)
        w -= np.einsum("ija,ja->ij",px,v) @ center
        if w.min() < 0:
            # Project back to the product of simplices.
            u = np.sort(w,axis=1)[:,::-1]
            cutoff = ((u.cumsum(axis=1)-1)/np.arange(1,m+1)).max(axis=1)
            w = np.maximum(0,w-cutoff[:,None])
    assert np.max(abs(w.sum(axis=1)-1))<2.e-12
    assert w.min() >= 0
    return initial,np.max(abs(residual())),w.mean(axis=0).min()


def experiment(rng,d):
    count = 65536
    B = np.zeros((d,d))
    B[:2,:2] = np.eye(2)
    B[:d-2,2:] = np.sqrt(55)/3*np.eye(d-2)
    o = haar(rng,d,count)
    P = (o @ B) @ o.transpose(0,2,1)
    assert np.max(abs(P@P-P)) < 1.e-13
    assert np.max(abs(np.linalg.eigvalsh((P+P.transpose(0,2,1))/2)[:,-1]-11/6)) < 1.e-13
    if d == 3:
        # Positive eigendirection of the symmetric part of I-P.
        _,basis = np.linalg.eigh(np.eye(d)-(B+B.T)/2)
        u = o @ basis[:,-1]
        angle = np.arange(6)*np.pi/6
        dirs = np.array([np.cos(angle),np.sin(angle)])
    else:
        dirs = np.eye(2)
    tests, scalar = [], []
    for frame in haar(rng,d,6):
        axes = frame[:,:2] @ dirs
        images = (P @ axes).transpose(0,2,1)
        scores = np.einsum("ija,aj->ij",images,axes)
        if d == 3:
            chosen = np.argmax(abs(u @ axes),axis=1)
            q = 8*np.pi/27
            w = q*np.eye(6)[chosen]+(1-q)/6
            scalar.append(scores[np.arange(count),chosen].mean())
            target = 2/3-9/(4*np.pi)
        else:
            gap = scores[:,0]-scores[:,1]
            w0 = .5-3*np.sign(gap)/(2*np.pi)
            w = np.column_stack((w0,1-w0))
            scalar.append(abs(gap).mean())
            target = np.pi/3
        tests.append(rebalance(images,w.copy()))
        tests.append(rebalance((P.transpose(0,2,1) @ axes).transpose(0,2,1),w.copy()))
    before,after,group = np.array(tests).T
    print("Dimension",d,"scalar prediction and sample range",
          *(format(x,".7f") for x in (target,min(scalar),max(scalar))))
    print("Maximum vector residual before and after, minimum group mass",
          *(format(x,".4g") for x in (before.max(),after.max(),group.min())))
    assert max(abs(np.array(scalar)-target)) < .025
    assert after.max()<1.e-9 and group.min()>.10


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    rng = np.random.default_rng(921606)
    for d in (3,4):
        experiment(rng,d)
