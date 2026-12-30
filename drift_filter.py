"""Exact median weights, tail variation, powers, and compression checks."""
from fractions import Fraction as R
from itertools import product
from drift_mixing import make,clock,power,scale,add,uniform,kron,doubly

def median(t):
    return 3*t*t-2*t**3

def weights(N):
    h=1/sum(R(1,j) for j in range(1,N+1))
    u=[R(0)]
    for j in range(1,N+1):
        u.append(u[-1]+h/j)
    w=[median(y)-median(x) for x,y in zip(u,u[1:])]
    assert all(v>0 for v in w) and sum(w)==1
    variation=R(0)
    for j in range(N-1,-1,-1):
        variation+=abs(w[j]-(w[j+1] if j+1<N else 0))
        f=u[j]*(1-u[j])
        assert variation*(j+1)<=6*h*(f+3*h)
        assert median(u[j])*(1-median(u[j]))>=3*f*f
    if N<=10:
        by_draws=[R(0)]*N
        for i,j,k in product(range(1,N+1),repeat=3):
            by_draws[sorted([i,j,k])[1]-1]+=h**3/(i*j*k)
        assert by_draws==w
    return w

def value(A,w):
    out=scale(A,R(0))
    for j,v in enumerate(w):
        out=add(out,power(A,j+1),v)
    return out

def run():
    for N in list(range(1,21))+[40,100,300]:
        weights(N)
    print("23 degrees passed exact weight and tail checks")
    for b,N,m in [(2,2,3),(3,3,3),(3,2,4)]:
        n=b*b
        S,C=clock(b)
        w=weights(N)
        Q=make(m,m,lambda i,j:R(int(i==j)+int(j==(i+1)%m),2))
        A=value(C,w)
        P=add(kron(A,Q),kron(add(value(S,w),A,-1),uniform(m)))
        assert doubly(P)
        assert power(P,n-1)==uniform(n*m)
        assert power(P,n-2)!=uniform(n*m)
        h=sum(map(sum,A))/n
        compression=make(m,m,lambda i,j:sum(P[a*m+i][d*m+j]
                                      for a in range(n) for d in range(n))/n)
        assert compression==add(uniform(m),add(Q,uniform(m),-1),h)
        print("Size",n*m,"exact uniformity at step",n-1,"compression factor",h)

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    run()
