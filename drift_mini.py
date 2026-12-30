"""A small stand-alone sum check for the interval needed by uniqueness.
Uses the root enclosure in drift_bluestein.py. No fast Fourier transform.
"""
from pathlib import Path
from math import isqrt
import sys
from drift_bluestein import cis,Q

HERE=Path(__file__).parent
n=128
S=10**12
D=S*Q


def regenerate(out):
    from drift_fft import solve
    p,v,_,_=solve(n,tau=1.,it=4000,tol=1.e-10)
    rows=[(int(S*max(p[i],0)),round(S*v[i].real),round(S*v[i].imag))
          for i in range(1,n)]
    Path(out).write_text("".join("%d %d %d\n"%row for row in rows))


def verify(path):
    rows=[(0,0,0)]+[tuple(map(int,row.split())) for row in
                    Path(path).read_text().splitlines()]
    assert len(rows)==n and all(len(row)==3 for row in rows)
    roots=[cis(2*j,n) for j in range(n)]
    # Each root is within 4/Q of its true complex value.
    def test(p):
        assert len(p)==n and min(p)>=0 and sum(p)<=S
        radii=[]
        val=0
        for k in range(n):
            x=y=0
            for j,m in enumerate(p):
                a,b=roots[k*j%n]
                x+=m*(Q-a)
                y+=m*b
            radii.append(isqrt(x*x+y*y)+1+4*S)
            if k==1:
                val=y-4*S
        return val,radii
    lo,radius=test([r[0] for r in rows])
    assert lo*100000>63343*max([D]+radius)
    assert sum(abs(a)+abs(b) for _,a,b in rows)<=S
    slack=0
    for j in range(n):
        score=S*roots[j][1]
        for k,(_,a,b) in enumerate(rows):
            x,y=roots[j*k%n]
            score-=a*(Q-x)+b*y
        slack=max(slack,score+8*S)
    upper=slack+sum(isqrt((a*a+b*b)*Q*Q)+1 for _,a,b in rows)
    assert 100000*(upper*n*n+5*D)<63374*n*n*D
    free=[0]+list(map(int,(HERE/"drift-relax.txt").read_text().split()))
    raw,rr=test(free)
    assert max(rr[2:-1])<D
    # Degree 63 smoothing prevents aliases of the unconstrained first order.
    h=[(j+1)*(64-j) for j in range(64)]
    assert raw*sum(a*b for a,b in zip(h,h[1:]))*100000>63567*D*sum(a*a for a in h)
    print("128-node direct check: 0.63343 < Gamma < 0.63374, relaxed > 0.63567")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    if len(sys.argv)==3 and sys.argv[1]=="--generate":
        regenerate(sys.argv[2])
        verify(sys.argv[2])
    else:
        verify(HERE/"drift-mini.txt")
