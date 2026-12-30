"""Exact finite mixing checks. Python standard library, no eigensolver."""
from fractions import Fraction as R


def make(m,n,f):
    return [[R(f(i,j)) for j in range(n)] for i in range(m)]


def trans(A):
    return list(map(list,zip(*A)))


def mul(A,B):
    BT=trans(B)
    return [[sum(x*y for x,y in zip(row,col)) for col in BT] for row in A]


def add(A,B,c=1):
    return [[x+c*y for x,y in zip(a,b)] for a,b in zip(A,B)]


def scale(A,c):
    return [[c*x for x in a] for a in A]


def uniform(n):
    return make(n,n,lambda i,j:R(1,n))


def ident(n):
    return make(n,n,lambda i,j:i==j)


def power(A,k):
    if k==0:
        return ident(len(A))
    if k==1:
        return A
    B=power(mul(A,A),k//2)
    return mul(A,B) if k%2 else B


def avg(A,N):
    H=sum(R(1,j) for j in range(1,N+1))
    out=scale(A,R(0))
    for j in range(1,N+1):
        out=add(out,power(A,j),1/(j*H))
    return out


def kron(A,B):
    m=len(B)
    n=len(A)*m
    return make(n,n,lambda i,j:A[i//m][j//m]*B[i%m][j%m])


def doubly(A):
    return all(min(row)>=0 and sum(row)==1 for row in A+trans(A))


def clock(b):
    n=b*b
    L=n-1
    alpha=R(b+1,b+2)
    beta=R(1,b*(b+1))
    U=make(n,L,lambda i,j:-R(1,b) if i==0 else int(i==j+1)-beta)
    assert mul(trans(U),U)==ident(L) and all(sum(col)==0 for col in trans(U))
    T=make(L,L,lambda i,j:j==i+1)
    C=make(n,n,lambda i,j:alpha*(i>0 and j==i+1))
    S=add(uniform(n),mul(mul(U,T),trans(U)),alpha)
    assert doubly(S) and min(map(min,add(S,C,-1)))>=0
    assert power(S,L)==uniform(n)
    return S,C


def run():
    for b in (2,3,4,5):
        S,C=clock(b)
        print("Clock",b*b,"checks passed.")
    for b,N,m in [(2,2,3),(3,3,3),(3,2,4)]:
        n=b*b
        S,C=clock(b)
        # I-Q is half the difference between identity and a cyclic shift.
        Q=make(m,m,lambda i,j:R(int(i==j)+int(j==(i+1)%m),2))
        A=avg(C,N)
        P=add(kron(A,Q),kron(add(avg(S,N),A,-1),uniform(m)))
        assert doubly(P)
        assert power(P,n-1)==uniform(n*m)
        assert power(P,n-2)!=uniform(n*m)
        # V^T P V should equal J + h (Q-J).
        h=sum(map(sum,A))/n
        compression=make(m,m,lambda i,j:sum(P[a*m+i][d*m+j]
                                      for a in range(n) for d in range(n))/n)
        assert compression==add(uniform(m),add(Q,uniform(m),-1),h)
        assert 0<h<1
        print("Size",n*m,"exact uniformity at step",n-1,"compression factor",h)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    run()
