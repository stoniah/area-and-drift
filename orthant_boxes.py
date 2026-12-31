"""Integer proof for the unbalanced same-orthant comparison on the outer region."""
from math import isqrt
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run with assertions")

D=1<<32
Q=1<<10
K=(1335*D+999)//1000


def mul(x,y):
    return x*y//D


def up(x,y):
    return -mul(-x,y)


@lru_cache(None)
def power(x,j):
    """Enclose (x/D)^(j/Q), all output bounds in units 1/D."""
    assert 0<=x<=2*D and 0<j<Q
    exponent=j
    a=b=D
    l=h=x
    bit=Q//2
    while j:
        l=isqrt(l*D)
        h=isqrt(h*D)+1
        if j>=bit:
            a=mul(a,l)
            b=up(b,h)
            j-=bit
        bit//=2
    assert a**Q <= x**exponent * D**(Q-exponent) <= b**Q
    return a,b


@lru_cache(None)
def vals(x,j):
    l,u=power(D+x,j)
    k,v=power(D-x,j)
    a=j*(D//Q)
    lo=max(a,(l-v)*D//(2*x)) if x else a
    hi=min(D,-((k-u)*D//(2*x))) if x else a
    return (l+k)//2,(u+v+1)//2,lo,hi


@lru_cache(None)
def block(l,h,i,j):
    # A decreases with the argument. Its deficit from 1, divided by
    # the exponent, decreases with the exponent (binomial expansion).
    # D(x) increases in the argument and in the exponent.
    lo=max(D-((D-vals(h,i)[0])*j+i-1)//i,
           (power(D+h,i)[0]+power(D-h,j)[0])//2)
    hi=min(D,(power(D+l,j)[1]+power(D-l,i)[1]+1)//2)
    return lo,hi,vals(l,i)[2],vals(h,j)[3]


def minimum(m,c,q,l,h):
    """Lower bound for m/y + c max(0,y-q) on [l,h]."""
    l=max(l,min(q,h))
    if m*D*D >= c*h*h:
        return m*D//h+mul(c,max(0,h-q))
    if m*D*D <= c*l*l:
        return (m*D//l if l else 0)+mul(c,max(0,l-q))
    return max(0,2*isqrt(m*c)-up(c,q))


def proves(x,b):
    # x > K^2 max_{0<=u<=1} (u^(2/7)-2b*u/K).
    if 7*b<=K:
        return x*D>K*(K-2*b)
    return x>0 and (7*x*D)**5*(7*b)**2 > (5*K*K)**5*K*K


def accepted(box):
    l,r,m,s,i,j=box
    if m>r:
        return True
    s=min(s,r)
    l=max(m,l)
    A,Ap,F,Fp=block(l,r,i,j)
    B,Bp,G,Gp=block(m,s,i,j)
    h=isqrt(A*B)
    d=isqrt(F*G)
    a=i*(D//Q)
    q=mul(l,m)
    u=up(r,s)
    assert h>0 and d>=a
    # Extra cross term from the exact product of costs.
    diff=max(0,mul(l-m,isqrt(B*F)),
             mul(l,isqrt(B*F))-up(s,isqrt(Ap*Gp)+1))
    M=mul(q,d-a)+diff*diff//(4*(D+K))
    c=mul(a,D-a)//2
    gain=min(minimum(M,cg,u,yl,yh) for yl,yh,cg in
             ((0,D//4,c),(D//4,D//2,7*c//6),
              (D//2,3*D//4,7*c//5),(3*D//4,D,17*c//10)))
    b=a+gain
    neg=mul(A,B)+mul(q,mul(F,G))+mul(2*h,b)
    if not proves(neg,b):
        return False
    b+=2*mul(a,q)
    pos=mul(A,B)-up(u,up(Fp,Gp))+mul(2*h,b)
    return proves(pos,b)


def certify(verify=None):
    assert 2**(Q-171)*Q**(2*Q) > (Q+2*171)**(2*Q)
    assert 5*410>2*Q and 1335**12>32*1000**12
    assert 3*K<5*D
    stack=[(3*D//8,D,0,D,171,410)]
    passed=0
    while stack:
        box=stack.pop()
        if accepted(box):
            if verify:
                verify(box)
            passed+=1
            continue
        l,r,m,s,i,j=box
        if passed>500000:
            raise ValueError(box)
        # Choice of split affects speed only. Resolve the singularity at 1.
        weights=((r-l)**3*D**2//max(1,D-l)**2 if r-l>1 else 0,
                 (s-m)**3*D**2//max(1,D-m)**2 if s-m>1 else 0,
                 (7*(j-i)*(D//Q))**3 if j-i>1 else 0)
        if max(weights)==0:
            raise ArithmeticError(box)
        k=2*weights.index(max(weights))
        middle=(box[k]+box[k+1])//2
        stack.append(box[:k]+(middle,)+box[k+1:])
        stack.append(box[:k+1]+(middle,)+box[k+2:])
    print("Power enclosures checked by exact integer powers",power.cache_info().misses)
    print("Both signs verified on",passed,"leaves of the binary subdivision.")


if __name__=="__main__":
    certify()
