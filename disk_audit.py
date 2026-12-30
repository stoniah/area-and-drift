"""Independent floating diagnostic for disk-witness.txt. NumPy only.
The integer proof uses disk_active.py instead.
"""
from pathlib import Path
import numpy as np


def audit():
    lines = [list(map(int,s.split())) for s in
             Path(__file__).with_name("disk-witness.txt").read_text().splitlines()]
    grid = 131072
    x = 2*np.pi*np.arange(grid)/grid
    bounds = {}
    for j in (802,820,875,950):
        v = np.zeros(grid, complex)
        for r,i,k,*z in lines:
            if r==0 and i==j:
                v[k]=complex(*z)*1.e-12
        h = max(0.,max(np.sin(x)-v.sum().real+np.fft.fft(v.conj()).real))
        bounds[j]=(h,abs(v).sum())
    for r,lower in [(1,.001),(2,.28),(4,.03),(6,.005)]:
        n = 200 if r==1 else 120
        margins=[]
        for i,jlist in [(800,[802]),(820,[802,820]),(850,[820,875]),
                        (925,[875,950]),(1000,[950])]:
            p = np.zeros(n)
            for mode,k,t,*z in lines:
                if mode==r and k==i:
                    p[t]=z[0]*1.e-12
            M=p.sum()
            assert M<=i/1000+1.e-14 and min(p)>=0
            c = (.25 if i<=820 else .5) if r==1 and i<=850 else 1.
            z = M-np.fft.fft(p)
            scale = max(1.,max(np.delete(abs(z),[r,n-r])))
            orders=np.arange(20001)
            w=(M-np.sinc(c*orders/n)**2*np.fft.fft(p)[orders%n])/scale
            assert np.max(np.delete(abs(w),r))<=1+1.e-13
            if r==1 and i==800:
                assert w[1].real>.798 and w[1].imag>.615
            for j in jlist:
                h,b=bounds[j]
                margins.append(w[1].imag-(h*i/1000+b)-lower*(abs(w[r])-1))
        assert min(margins)>0
        print("order",r,"smallest sampled slack",format(min(margins),".7g"))


if __name__=="__main__":
    audit()
