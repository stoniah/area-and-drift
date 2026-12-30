"""An independent check of the four-plane example and local transversality.

Rational interpolation of squared areas of deformed frames. No differentiation
library, no formula for the lower block, no imports from the other checkers.
"""
from fractions import Fraction as R
from itertools import product

pairs = ((0,1),(0,2),(0,3),(2,3),(3,1),(1,2))
signs = list(product((-1,1), repeat=2))


def frame(a, z):
    r,w,u,v = z
    return [[R(1),R(0),-v/a,u/a], [R(0),a,r,w]]


def squared(columns, reciprocal, alpha):
    l,r = columns
    p = [l[i]*r[j]-l[j]*r[i] for i,j in pairs]
    return sum((p[i]+p[i+3]/d)**2 + alpha*(p[i+3]/d)**2
               for i,d in enumerate(reciprocal))


def energy(a,z,recip,alpha,i,j,step):
    cols = frame(a,z)
    for col in cols:
        col[i] += step*col[j]
    return squared(cols,recip,alpha)


def sample(a,z,recip,alpha):
    # For rank-one ambient shears the wedge is affine, so the energy is
    # quadratic and its derivative is exactly a two-point difference.
    q = squared(frame(a,z),recip,alpha)
    m = [(energy(a,z,recip,alpha,i,j,1)-energy(a,z,recip,alpha,i,j,-1))/4
         for i,j in product(range(4),repeat=2)]
    return q,m


def jacobian(a,recip,alpha):
    S = [0]*16
    cols = []
    for b,c in signs:
        z = [a*b,a*c,-(a-1)*recip[1]*b,-(a-1)*recip[2]*c]
        q,m = sample(a,z,recip,alpha)
        assert q == 3*a/2
        S = [x+y/(4*q) for x,y in zip(S,m)]
        # Vary any one chart entry. The frame wedge stays affine in it
        # and both the energy and its shear coefficients are quadratic.
        for j in range(4):
            def move(t):
                z1 = list(z)
                z1[j] += t
                return sample(a,z1,recip,alpha)
            l,L = move(-1)
            r,U = move(1)
            cols.append([((U[i]-L[i])*q-(r-l)*m[i])/(8*q*q)
                         for i in [5,6,7,9,10,11,13,14,15]])
    assert S == [2]+[0]*15
    return cols


def determinant(cols):
    A = [list(col) for col in cols]
    d = 1
    for i in range(len(A)):
        k = next((j for j in range(i,len(A)) if A[j][i]), None)
        if k is None:
            return 0
        if k!=i:
            d = -d
            A[k],A[i] = A[i],A[k]
        d *= A[i][i]
        for j in range(i+1,len(A)):
            c = A[j][i]/A[i][i]
            A[j] = [x-c*y for x,y in zip(A[j],A[i])]
    return d


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    jacobian(R(3),(1,1,-2),R(1,8))
    J = jacobian(R(4),(1,2,-3),R(1,9))
    d = determinant(J[:9])
    assert d == -R(325,470184984576)
    print("Both means diag(2,0,0,0) from squared frame areas.")
    print("Determinant by rational interpolation and elimination",d)
