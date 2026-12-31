"""Independent rational replay and automatic coverage check for sign_boxes.
Python standard library. The two programs share the hand reduction and grid.
"""
from functools import lru_cache
from fractions import Fraction as F
from math import comb,isqrt,lcm
import sign_boxes as source

if not __debug__:
    raise RuntimeError("Enable assertions")

def root7(x,k):
    lo,hi=0,2**20
    z=x**k
    while lo+1<hi:
        mid=(lo+hi)//2
        if F(mid,2**20)**7<=z:
            lo=mid
        else:
            hi=mid
    a,b=F(lo,2**20),F(hi,2**20)
    assert a**7<=z<=b**7
    return a,b

def central():
    worst=0
    for i in range(256):
        r,s=F(i,256),F(i+1,256)
        x=5*root7(s/5,2)[1]-root7(1-s,2)[0]
        y=root7(1-r,12)[1]-5*root7(r/5,12)[0]
        worst=max(worst,max(x,0)*max(y,0))
    assert worst<F(8,9)
    print("Signed product bound < 8/9 passed on 256 intervals")

@lru_cache(None)
def power(x,j):
    # Check every bracket used in this implementation by two exact powers.
    assert 0<=x<=1 or 1<=x<=2
    assert (x*source.D).denominator==1
    lo,hi=source.power(int(x*source.D),j)
    d=source.D
    n=2*source.Q
    y=int(x*d)**j*d**(n-j)
    assert lo**n<=y<=hi**n
    return F(lo,d),F(hi,d)

@lru_cache(None)
def coord(l,r,i,j,flip):
    # Interval for the smaller and larger components of each covector.
    al=(power(1+r,2*i)[0]+power(1-r,2*j)[0])/2
    ah=min(F(1),(power(1+l,2*j)[1]+power(1-l,2*i)[1])/2)
    bl=max(0,(power(1+l,2*i)[0]-power(1-l,2*i)[1])/2)
    bh=(power(1+r,2*j)[1]-power(1-r,2*j)[0])/2
    base=max(1,((1+l)*power(1+l,2*i)[0]+(1-l)*power(1-l,2*i)[0])/2)
    one=F(1)
    if flip:
        return (l,r),(one,one),(bl,bh),(al,ah),base,al
    return (one,one),(l,r),(al,ah),(bl,bh),base,l*bl

def interval_product(f,g):
    return f[0]*g[0],f[1]*g[1]

def positive(coefficients,depth=0):
    # Subdivide the Bernstein form at one half using integer operations.
    if min(coefficients)>0:
        return
    assert depth<24 and coefficients[0]>0 and coefficients[-1]>0
    left,right=[],[]
    row=coefficients
    while row:
        left.append(row[0]<<(len(row)-1))
        right.append(row[-1]<<(len(row)-1))
        row=[a+b for a,b in zip(row,row[1:])]
    positive(left,depth+1)
    positive(right[::-1],depth+1)

def small(L,C,R,I):
    if not I:
        assert L<=0 and L-C+R<0
        return
    # Certify I - L u^2 + C u^7 - R u^12 > 0 directly.
    mult=lcm(I.denominator,(L/66).denominator,(C/792).denominator,R.denominator)
    a,b,c,d=int(I*mult),int(L*mult/66),int(C*mult/792),int(R*mult)
    assert I-L+C-R>0,(float(I),float(L),float(C),float(R))
    positive([a-b*comb(k,2)+c*comb(k,7)-(d if k==12 else 0)
              for k in range(13)])

def bound(e,z,i):
    v=power(min(z,e[1]),source.Q+i)[1]
    if e[0]:
        low=power(e[0],source.Q-i)[0]
        if low:
            v=min(v,z/low)
    return v

def check(box,kind,band):
    l,r,m,s=[F(k,source.D) for k in box[:4]]
    i,j=box[4:]
    if kind!=1:
        if m>r:
            return
        l,s=max(l,m),min(s,r)
    f=coord(l,r,i,j,kind==2)
    g=coord(m,s,i,j,kind!=0)
    X,Y,P,Q=[interval_product(f[k],g[k]) for k in range(4)]
    left,right,num,den,v,w=band
    price,A,B=F(num,den),F(v,1000),F(w,1000)
    for tau in set((left,right)):
        charge=2*price**2*tau
        product=(f[4]+(tau-1)*f[5])*(g[4]+(tau-1)*g[5])
        C=2*price*F(isqrt(int(2**100*product)),2**50)
        assert C>0 and C**2<=4*price**2*product
        for sx in (1,-1):
            I=B if kind else A if sx==1 else F(0)
            H=F(0) if sx==1 else 2*A+B if kind else A+B
            for sy in (-1,1):
                L=min(F(1),max(sx*p for p in P)+max(-sy*q for q in Q))
                if not kind and sx<0:
                    L=min(L,F(0))
                T=charge if sy==1 else F(0)
                small(L,C,H*X[1]+T*Y[1],I)
                if kind:
                    assert C>L
                    for e in [X,tuple(map(max,X,Y))]:
                        if not e[1]:
                            continue
                        term=L if L>=0 else L*power(e[0],source.Q-i)[0]
                        assert (term+T*bound(e,Y[1],i)+H*bound(e,X[1],i)
                                < C+I*power(e[0],source.Q+j)[0])

def main():
    central()
    assert source.Q==1024 and source.D==2**34
    assert 6*171>1024 and 410*5>=2048
    assert 2**(1024-171)*1024**2048>(1024+2*171)**2048
    bands=source.BANDS
    assert bands[0][0]==2 and bands[-1][2]*6==bands[-1][3]
    assert all(a[1]==b[0] for a,b in zip(bands,bands[1:]))
    roots={(k,b):set() for k in range(3) for b in bands}
    def visit(box,kind,band):
        a,b,n,d,x,y=band
        assert 0<a<=b and n>0 and d>0 and x>y>0
        check(box,kind,band)
        seen=roots[kind,band]
        assert box not in seen
        seen.add(box)
    source.certify(visit)
    count=sum(map(len,roots.values()))
    for leaves in roots.values():
        def cover(region):
            if region in leaves:
                leaves.remove(region)
                return
            # Find a coordinate on which all leaves split at its midpoint.
            inner=[q for q in leaves if all(region[k]<=q[k]<q[k+1]<=region[k+1]
                                               for k in [0,2,4])]
            assert inner
            for k in [0,2,4]:
                mid=(region[k]+region[k+1])//2
                if region[k]<mid and all(not(q[k]<mid<q[k+1]) for q in inner):
                    cover(region[:k+1]+(mid,)+region[k+2:])
                    cover(region[:k]+(mid,)+region[k+1:])
                    return
            raise AssertionError(region)
        cover((0,2**34,0,2**34,171,410))
        assert not leaves
    print("Rational replay, exact powers and coverage passed",count,power.cache_info().misses)

if __name__=="__main__":
    main()
