"""Direct shear interpolation of the equal-weight three-plane example."""
from fractions import Fraction as R
from itertools import product
from atomic_jets import frame, determinant, pairs

H=[[0,1,2],[1,0,3],[2,3,0]]
D=[[-9,6,3],[6,-4,2],[3,2,-1]]
assert all(sum(H[i][k]*D[k][j] for k in range(3))==12*(i==j)
           for i,j in product(range(3),repeat=2))

def measure(i,z):
    order=[0,i+1,(i+1)%3+1,(i+2)%3+1]
    def area(a,b,h):
        u,v=[[col[order.index(j)] for j in range(4)] for col in frame(R(4),z)]
        u[a]+=h*u[b]
        v[a]+=h*v[b]
        w=[u[c]*v[d]-v[c]*u[d] for c,d in pairs]
        cy=[sum(j*k for j,k in zip(row,w[3:]))/12 for row in D]
        return sum((x+t)**2+t**2/9 for x,t in zip(w,cy))
    return area(0,0,0),[(area(a,b,1)-area(a,b,-1))/4 for a,b in product(range(4),repeat=2)]

def check():
    sub=(5,6,7,9,10,11,13,14,15)
    allmat=[]
    J=[]
    for i in range(3):
        z=[0,0,-3*H[(i+1)%3][i],-3*H[(i+2)%3][i]]
        q,m=measure(i,z)
        assert q==2
        allmat.append([x/q for x in m])
        for j in range(4):
            q1,m1=measure(i,[x+int(k==j) for k,x in enumerate(z)])
            q2,m2=measure(i,[x-int(k==j) for k,x in enumerate(z)])
            J.append([((m1[k]-m2[k])*q-m[k]*(q1-q2))/(6*q*q) for k in sub])
    assert [sum(col)/3 for col in zip(*allmat)]==[2]+[0]*15
    J=J[:8]+[[allmat[0][j]-allmat[2][j] for j in sub]]
    d=determinant(J)
    print("Three equal weights, rank one. Variable-weight derivative minor",d)
    assert d==R(455,459165024)

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check()
