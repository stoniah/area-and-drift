"""Exact interval certificate for the fourth-derivative test. Standard library.
Run after drift_bluestein.py and drift_arc.py. Imports and reruns the residue checks.
"""
from drift_residues import (F, PL, PU, G, N, c, raw, coeff, D, ceil, upper_d,
                            lower_d, isqrt)

if not __debug__:
    raise RuntimeError("Run without -O")

def cap(j):
    return {1:F(".246"), 2:F("1.05"), 3:0, 4:F(".88"), 5:0,
            6:F(".86"), 7:0}.get(j,F(".90"))


# Enclose the directions by Euclidean distance. Exclude weak witness entries.
def up_root(r):
    return F(1+isqrt(r.numerator*D**2//r.denominator), D)


ratio = {1:F(".634")/F(".773"), 3:0, 5:0, 7:0}
for j in range(2,34):
    x,y = raw[j]
    if x <= 10**11:
        continue
    assert y>0 and raw[-j] == (x,-y) and j not in ratio
    err=up_root(F(6*10**10,x))+F(5*j*j,N*N)
    b_hi=up_root(F(y*y,x*x+y*y))+err
    u_lo=up_root(F(x*x,x*x+y*y))-F(1,D)-err
    assert u_lo>0 and b_hi-2*err-F(1,D)>0
    ratio[j]=b_hi/u_lo
print("Direct or vanishing rows", sorted(ratio))

K,J=1536,3200
weights=[0]
for j in range(1,J+1):
    if j in ratio:
        w=ratio[j]
    else:
        assert j>8 and coeff(j)>0
        w=coeff(j)/PL/F(".93")
    weights.append(ceil(2*cap(j)*w))
assert 2/(PL*(1-F(K,J)**2))<1
tail=ceil(2*F(".9")/F(".93")/J)
lowest,highest=D,0
for n in range(1,K+1):
    remain=D*D//4-sum(lower_d(j,n)**2 for j in ratio)
    radius=ceil(2*F(".9")*F(".070")/F(".93")*F(1+isqrt(remain),D))
    positive=sum(weights[j]*upper_d(j,n) for j in range(n+1,J+1,2))
    negative=sum(weights[j]*upper_d(j,n) for j in range(n-1,0,-2))
    lo=246000000+lower_d(1,n)-(negative+D-1)//D-radius
    hi=247000000+upper_d(1,n)+(positive+D-1)//D+radius+tail
    assert hi < (540000000 if n==2 else 479000000), (n,hi)
    if cap(n) and n!=1:
        assert hi + D//2 < D*cap(n), (n,hi)
    if n==7:
        assert lo > 112000000
        # If beta_7 <= .13, lambda_6 < .35+.13+.142=.622.
        assert ratio[6] > F(".18") and lower_d(6,7)>D*F(".29")
        gain=2*(cap(6)-F(".622"))*F(".18")*F(".29")
        assert F(".112")+gain > F(".13")
    else:
        assert lo > 130000000, (n,lo)
        lowest=min(lowest,lo)
    if n==6:
        assert hi<350000000
    if n!=2:
        highest=max(highest,hi)
print("Finite bounds in billionths, excluding orders 7 below and 2 above",
      lowest,highest)
# For n>K use the central truncation at K/2 and the residual l2 bound.
H=K//2
assert sum(weights[:H+1])<30*D
assert max(2+4*sum(c[2::2]),4*sum(c[1::2]))/PL/(1-F(8,H)**2)<1
loss=30*F(2*H,1)/PL/(K*K-H*H)+F(".90")/F(".93")*(up_root(F(1,H))+F(".070"))
assert F(".246")-loss>F(".130")
assert F(".247")+F(2,1)/PL/(K*K-1)+loss<F(".40")
assert 3*F(".09")*PU<1
assert F(".479")<F(".959")/2
assert F(".09")*PU/2<F(".142")
# Bound the exponential by its power series with consecutive tail ratios <= x/4.
x=G*F(".09")
assert x+x*x/2+x**3/6/(1-x/4)<F(".244")
assert F(".130")-F(".244")/2==F(".008")
print("Tail, bootstrap, order 7 and Volterra margin 0.008 verified")
