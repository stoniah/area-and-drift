"""Exact integer test of the rank obstruction in dimension four. Python 3."""
from fractions import Fraction as F
from itertools import product

# (01,02,03,23,31,12), using zero-based indices.
pairs = [(0,1),(0,2),(0,3),(2,3),(3,1),(1,2)]
C = [F(1), F(1), F(-1,2)]


def inner(v,w):
    return sum((v[i]+c*v[3+i])*(w[i]+c*w[3+i]) +
               c*c*v[3+i]*w[3+i]/8 for i,c in enumerate(C))


def wedge(u,v):
    return [u[i]*v[j]-u[j]*v[i] for i,j in pairs]


def deriv(t, i, j):
    # E_ij acting on the two slots, computed in ambient coordinates.
    d = [[0]*4 for _ in range(4)]
    for (a,b), c in zip(pairs,t):
        d[a][b] = c
        d[b][a] = -c
    return [int(a==i)*d[j][b]+int(b==i)*d[a][j] for a,b in pairs]


def matmul(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]


def check():
    S = [[0]*4 for _ in range(4)]
    seen = set()
    for b,c in product((-1,1), repeat=2):
        t = [3,3*b,3*c,-2,-2*b,4*c]
        u = [1,0,-F(t[5],3),F(t[4],3)]
        v = [0]+t[:3]
        assert wedge(u,v) == t
        q = inner(t,t)
        assert q == F(9,2)
        A = [[inner(t,deriv(t,i,j))/q for j in range(4)] for i in range(4)]
        assert matmul(A,A)==A and sum(A[i][i] for i in range(4))==2
        assert [A[i][i] for i in range(4)] == [2,0,0,0]
        seen.add(tuple(t))
        for i,j in product(range(4),repeat=2):
            S[i][j] += A[i][j]/4
    assert len(seen)==4
    assert S == [[2,0,0,0],[0]*4,[0]*4,[0]*4]
    print("Four simple planes, Q = 9/2, each first variation matrix idempotent of trace 2.")
    print("Mean normalized first variation = diag(2, 0, 0, 0), rank 1.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check()
