"""Midpoint checks. Python 3 and NumPy 2.2.5. No optimization required."""
from fractions import Fraction as F
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")

def margins():
    assert F(".56")**6*32 < 1 and F(".56")*F(4,3)>F(5,7)
    assert F(5,7)**5*F(2,7)**2 < F(".56")**5
    assert F("1.335")**12>32
    assert F("1.335") < F(".92")*F(7,6)*(1+F(55,216))
    assert (F(5,7)*F("1.335")**2)**5*F(".92")**2 < F("1.25")**5
    assert F("1.25")**3<2
    assert F(".629")**3*4<1 and F(".66")**5*8>1
    assert F("1.588")**3>4 and F("1.23")**10<8
    assert F("1.588")-F(2,3)*F(".629")*F("1.23")<F("1.08")
    assert F(".79")**3*2<1 and F(".79")+F(2,3)*F(".629")>F("1.20")
    assert 2*F(".66")*F(".7")<1
    print("Rational comparisons passed")


P0 = 1.167278434089246
rng = np.random.default_rng(907663)
J = [1,0,3,2,5,4]


def plane(x, offset):
    w = np.stack((x,1-x,np.ones_like(x)),axis=1)
    return (np.repeat(np.sqrt(w),2,axis=1) * [1,1,1,1,1,-1] *
            np.exp(np.repeat(offset,2,axis=1)*[1,-1,1,-1,1,-1]))


def dual(x,p):
    return np.sign(x)*abs(x)**(p-1)


def dot(x,y):
    return (x*y).sum(axis=1)


def geometry(p,n):
    x=rng.random(n)
    t=plane(x,rng.uniform(-2,2,(n,3)))
    u=plane(rng.random(n),rng.uniform(-2,2,(n,3)))
    tilt=rng.uniform(-2,2,n//2)
    a0=rng.uniform(-1,1,(n//2,2))
    t[:n//2]=plane(x[:n//2],np.column_stack((a0,tilt)))
    u[:n//2]=plane(1-x[:n//2],np.column_stack((a0[:,::-1],-tilt)))
    # In this block the two positive products nearly exchange. Only one
    # positive cross term remains appreciable before reversing signs.
    j=n//8
    eps=np.exp(rng.uniform(-26,-20,j))
    shift=np.log(rng.uniform(2.1,3.8,j)/np.sqrt(eps*(1-eps)))/2
    offsets=np.column_stack((shift,np.zeros((j,2))))
    t[-j:]=plane(1-eps,offsets)
    u[-j:]=plane(eps,-offsets)
    for X in (t,u):
        X/=np.sum(abs(X)**p,axis=1,keepdims=True)**(1/p)
        assert np.max(abs(dot(X,X[:,J])))<1e-14
    g,h=dual(t,p),dual(u,p)
    D,Q=dot(t,u[:,J]),dot(g,h[:,J])
    W=1-dot(g,u)*dot(h,t)
    m,v,M,H=(t+u)/2,(t-u)/2,(g+h)/2,(g-h)/2
    U,V=dot(m,M)/2,dot(v,H)/2
    assert np.max(abs(W-16*U*V+4*dot(m,H)*dot(v,M)))<4e-15
    gap=16*U*V+D*Q
    assert np.min(gap)>0
    singleton=(D>0)&(Q<0)
    assert singleton.sum()>=j
    print("p, planes tested in pairs, adverse singletons, minimum midpoint gap",
          p,n,singleton.sum(),round(gap.min(),11))


def reduced(p,n):
    a=p-1
    b=p/2
    theta=min(a/b,(1-2*a)/(1-a))
    y=np.exp(rng.uniform(-17,0,n))
    r,s=rng.random((2,n))
    s*=rng.choice([-1,1],n)
    z=rng.random(n)
    j=n//3
    r[:j]=np.sqrt(y[:j])
    s[:j]=np.clip(-r[:j]*(1+rng.normal(0,.01,j)),-1,1)
    z[:j]=1
    z*=2**(1-b)*(1-y)**b
    A=((1+r)**a+(1-r)**a)/2
    B=((1+s)**a+(1-s)**a)/2
    H=((1+r)**a-(1-r)**a)/2
    K=((1+s)**a-(1-s)**a)/2
    h=np.sqrt(A*B)
    v=np.sqrt(r*H*s*K)
    L=2**(1-a-(1-b)*theta)*z**theta*(1-y)**(a-b*theta)-A*B+H*K
    lower=(2*(z+h)*a*abs(y+r*s)*(1-y)**(b-1)+2*z*v+
           h*v+(A*s*K+B*r*H)/2)
    print("Exploratory unbalanced test, p, count, maximum target / bound",
          p,n,round(np.max(y*L/lower),10))


def failed_bounds():
    # A geometric mean across complementary wedge differences loses too much.
    t=plane(np.array([.505]),np.array([[0,0,-.005]]))[0]
    u=plane(np.array([.495]),np.array([[0,0,.005]]))[0]
    z=t*u[J]
    product=z.sum()*dual(z,P0).sum()
    A=np.outer(t,u)
    B=(A-A.T)*(dual(A,P0)-dual(A.T,P0))
    am=np.sqrt(B*B[J][:,J]).sum()/2
    assert product+am<0<product+B.sum()/2
    print("Complementary AM, adverse cost, actual cost",am,-product,B.sum()/2)
    # The Mazur-coordinate wedge loses on a different pair.
    def graph(a,b,c,d):
        return np.array([1.,a*d-b*c,b,c,d,-a])
    t=graph(1.011,4,-4,-1.011)
    u=graph(-.127,.078,-.078,.127)
    z=t*u[J]
    product=z.sum()*dual(z,P0).sum()
    X,Y=dual(t,1+P0/2),dual(u,1+P0/2)
    lower=4*(P0-1)/P0**2*((X@X)*(Y@Y)-(X@Y)**2)
    A=np.outer(t,u)
    actual=((A-A.T)*(dual(A,P0)-dual(A.T,P0))).sum()/2
    assert product+lower<0<product+actual
    print("Mazur estimate, adverse cost, actual cost",lower,-product,actual)


if __name__=="__main__":
    margins()
    failed_bounds()
    for p in (P0,1.18,1.25,4/3,1.4):
        geometry(p,40000)
        reduced(p,150000)
