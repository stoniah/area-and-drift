"""Regenerate a 128-point proposal with the first disk omitted."""
from identity_explore import optimize
from math import floor
import sys
n=128
f,u,dual,y=optimize(n,omit=True)
with open(sys.argv[1] if len(sys.argv)>1 else "relax-new.txt","w") as out:
    print(*[floor(10**12*x*.9999) for x in u],file=out)
