"""Check the entire residual list with integer and rational operations only.
Run python3 -S -B sparse_verify.py [file] in the source directory.
"""
import sys
from pathlib import Path
from sparse_cases import cases,lower,F

if not __debug__:
    raise RuntimeError("Run without -O so assertions are active.")


def power(x,y,k):
    u,v = 1,0
    for _ in range(k):
        u,v = x*u-y*v,y*u+x*v
    return u,v


def verify(labels,row):
    assert len(row)>0 and len(row)%7==0
    sums = [F(0)]*len(labels)
    mass = 0
    for i in range(0,len(row),7):
        x,y,d,c,s,g,w = row[i:i+7]
        assert min(d,g,w)>0 and x*x+y*y==d*d and c*c+s*s==g*g
        mass += w
        for j,k in enumerate(labels):
            u,v = power(x,y,k)
            D = d**k
            assert u*u+v*v==D*D
            sums[j] += F(w*(c*(D-u)+s*v),g*D)
    assert min(sums)>0
    bound = mass/min(sums)
    assert bound < lower(len(labels))
    return bound


def run(path):
    assert all(1-t<lower(n) for n,t in enumerate(
        [F(2,5),F(2,7),F(2,9),F(4,21),F(8,49)],start=2))
    assert F(3,4)<lower(4)
    assert F(3,1)/(4-(3*F(355,113)/15)**2)<lower(6)
    expected = {v for n in (5,6) for v in cases(n)}
    found = {}
    for line in Path(path).read_text(encoding="ascii").splitlines():
        n,*row = map(int,line.split())
        v = tuple(row[:n])
        assert v in expected and n==len(v) and v not in found
        found[v] = verify(v,row[n:])
    assert set(found)==expected
    for n in (5,6):
        group = [v for v in found if len(v)==n]
        worst = max(group,key=found.get)
        # Report outward-rounded integers in units of one part per billion.
        hi = found[worst]*10**9
        lo = lower(n)*10**9
        print("jumps",n,"checked",len(group),"largest upper (ppb)",-(-hi//1),
              "benchmark lower (ppb)",lo//1,"largest at",worst)


if __name__=="__main__":
    run(sys.argv[1] if len(sys.argv)>1 else "sparse_witness.txt")
