"""Integer comparison for arbitrary signs of the six coordinate minors.
Only the standard library is needed. Use Python with assertions enabled.
"""
from functools import lru_cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")

D=1<<34
Q=1024
# Endpoints of tau, price numerator/denominator, intercepts in thousandths.
BANDS=((2,3,44,100,490,370),
       (3,4,40,100,520,330),
       (4,6,35,100,590,310),
       (6,9,30,100,630,280),
       (9,12,26,100,630,260),
       (12,18,22,100,635,250),
       (18,25,19,100,665,255),
       (25,25,1,6,695,260))

def down(x,y):
    return x*y//D

def up(x,y):
    return -down(-x,y)

@lru_cache(None)
def power(x,j):
    """Enclose (x/D)^(j/(2 Q)) on scale D by directed square roots."""
    assert 0<=x<=2*D and 0<j<2*Q
    lo=hi=D
    r=s=x
    bit=Q
    while j:
        r=isqrt(D*r)
        s=isqrt(D*s)+1
        if j>=bit:
            lo=down(lo,r)
            hi=up(hi,s)
            j-=bit
        bit//=2
    return lo,hi

@lru_cache(None)
def axis(l,h,i,j,cross):
    plus=power(D+l,2*i)
    minus=power(D-l,2*i)
    small=power(D-h,2*j)
    high=power(D+h,2*j)
    # A and B on one coordinate. A decreases in r. B increases in r and a.
    al=(power(D+h,2*i)[0]+small[0])//2
    ah=min(D,(power(D+l,2*j)[1]+power(D-l,2*i)[1]+1)//2)
    bl=max(0,(plus[0]-minus[1])//2)
    bh=(high[1]-small[0]+1)//2
    # Lower bound for A + r B by monotonicity in r and p.
    base=max(D,((D+l)*plus[0]+(D-l)*minus[0])//(2*D))
    if cross:
        return l,h,D,D,bl,bh,al,ah,base,al
    return D,D,l,h,al,ah,bl,bh,base,down(l,bl)

def small(L,C,R,I):
    """Prove (L-Ct+Rt^2)t^(2/5) < I for positive t<=1."""
    if L-C+R>=I:
        return False
    if L<=0:
        return True
    assert C>0 and I>0
    disc=49*C*C-96*R*L
    if disc<=0:
        return True
    # The smaller stationary root is 4L/(7C+sqrt(disc)).
    den=7*C+isqrt(disc)
    if 4*L>=den+1:
        return True
    t=4*L*D//(den+1)
    u=min(D,4*L*D//den+1)
    v=L-down(C,t)+up(R,up(u,u))
    return v<=0 or v**5*u**2<I**5*D**2

def accepts(box,kind,band,debug=False):
    l,r,m,s,i,j=box
    if kind!=1:
        if m>r:
            return True
        l=max(l,m)
        s=min(s,r)
    f=axis(l,r,i,j,kind==2)
    g=axis(m,s,i,j,kind!=0)
    x0=down(f[0],g[0])
    x=up(f[1],g[1])
    y0=down(f[2],g[2])
    y=up(f[3],g[3])
    pl,ph=down(f[4],g[4]),up(f[5],g[5])
    ql,qh=down(f[6],g[6]),up(f[7],g[7])
    left,right,num,den,A,B=band
    for tau in (left,right) if left<right else (left,):
        C=2*num*isqrt((f[8]+(tau-1)*f[9])*(g[8]+(tau-1)*g[9]))//den
        d=(2*num*num*tau*D+den*den-1)//(den*den)
        for neg in (False,True):
            I=((B if kind else 0 if neg else A)*D)//1000
            H=(((B+2*A if kind else A+B)*D+999)//1000 if neg else 0)
            for positive in (True,False):
                L=min(D,(-pl if neg else ph)+(-ql if positive else qh))
                if not kind and neg:
                    L=min(L,0)
                R=up(H,x)+(up(d,y) if positive else 0)
                if (kind and C<=L) or not small(L,C,R,I):
                    if debug:
                        print("small",kind,tau,neg,positive,L/D,C/D,R/D,I/D)
                    return False
                if kind==0:
                    continue
                # w >= 1. Endpoints at wx=1 or wy=1 with x<=y.
                for e0,e in ((x0,x),(max(x0,y0),max(x,y))):
                    if e==0:
                        continue
                    F=L if L>=0 else up(L,power(e0,Q-i)[0])
                    F-=down(I,power(e0,Q+j)[0])
                    for coef,k in ((H,x),(d if positive else 0,y)):
                        if not coef or not k:
                            continue
                        value=power(min(e,k),Q+i)[1]
                        if e0>0:
                            den0=power(e0,Q-i)[0]
                            if den0>0:
                                value=min(value,(k*D+den0-1)//den0)
                        F+=up(coef,value)
                    if F>=C:
                        if debug:
                            print("large",kind,tau,neg,positive,L/D,C/D,F/D,e/D)
                        return False
    return True

def certify(verify=None):
    assert 2**(Q-171)*Q**(2*Q)>(Q+2*171)**(2*Q)
    count=0
    for band in BANDS:
        for kind in range(3):
            stack=[(0,D,0,D,171,410)]
            leaves=0
            while stack:
                box=stack.pop()
                if accepts(box,kind,band):
                    if verify:
                        verify(box,kind,band)
                    leaves+=1
                    continue
                l,r,m,s,i,j=box
                weights=((r-l)**3*D**2//max(1,D-l)**2 if r-l>1 else 0,
                         (s-m)**3*D**2//max(1,D-m)**2 if s-m>1 else 0,
                         (4*(j-i)*(D//Q))**3 if j-i>1 else 0)
                if max(weights)==0 or leaves>=500000:
                    accepts(box,kind,band,True)
                    raise ArithmeticError(box,kind,band)
                k=2*weights.index(max(weights))
                middle=(box[k]+box[k+1])//2
                stack.append(box[:k]+(middle,)+box[k+1:])
                stack.append(box[:k+1]+(middle,)+box[k+2:])
            count+=leaves
            print(band[0],kind,leaves,flush=True)
    print("Total leaves",count,"power enclosures",power.cache_info().misses)

if __name__=="__main__":
    certify()
