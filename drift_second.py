"""A positive measure beating the optimum after removal of only disk one."""
import sys
from pathlib import Path
from drift_verify import Q,roots,fft,ceilnorm


def verify(file):
    n=128
    p=list(map(int,Path(file).read_text().split()))
    assert len(p)==n-1 and min(p)>=0 and sum(p)<=10**12
    t,et=roots(n)
    x=[(v*(Q//10**12),0) for v in [10**12-sum(p)]+p]
    z,ez=fft(x,t,et)
    M=max(ceilnorm(Q-a,b) for a,b in z[2:-1])+ez
    assert M<=Q
    # Positive trigonometric kernel of degree 63 with rational coefficients.
    c=[(j+1)*(64-j) for j in range(64)]
    d=sum(a*a for a in c)
    s=sum(a*b for a,b in zip(c,c[1:]))
    b1=-z[1][1]-ez
    low=b1*s*10**10//(d*Q)
    print("relaxed cyclic radius ceiling at scale 1e10",(M*10**10+Q-1)//Q)
    print("kernel first coefficient",s,"/",d)
    print("smoothed first sine lower at scale 1e10",low)
    assert low>6350000000


if __name__=="__main__":
    if not __debug__:raise SystemExit("use Python assertions")
    verify(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("drift-relax.txt"))
