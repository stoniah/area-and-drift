"""Independent polynomial root diagnostic for large grid denominators."""
import numpy as np
from numpy.polynomial.chebyshev import Chebyshev
from drift_ladders import solve


def roots(q,p,J):
    T,ts,w,x,M = solve(q,p,J,polynomial=True)
    coef = np.zeros((T+q)//2+1)
    coef[0] = float(M)
    for v,y in zip(w,x):
        j = round(float(T*y/2))
        assert abs(T*y-2*j)<1e-50
        coef[j] -= float(M*v)
    corr = np.correlate(coef,coef,"full")[len(coef)-1:]
    corr[1:] *= 2
    P = Chebyshev(corr)
    r = P.deriv().roots()
    real = [float(t.real) for t in r if abs(t.imag)<1e-7 and abs(t.real)<1]
    points = np.sort([-1.0,1.0]+real)
    values = P(points)
    active = points[abs(values-1)<1e-9]
    expected = np.sort([np.cos(2*float(t)/T) for t in ts[:q//2+1]])
    assert len(active)==len(expected)
    assert np.max(abs(active-expected))<1e-9
    assert np.max(values)<1+1e-10
    other = values[abs(values-1)>=1e-9]
    return P.degree(),len(real),len(active),1-max(other),max(abs(1-P(expected)))


if __name__=="__main__":
    print("q p J degree interior_roots peak_classes runner_up_gap peak_error")
    for q,p in [(10,3),(11,4),(12,5),(13,6),(15,13),(16,7),(17,1)]:
        degree,num,peaks,gap,err = roots(q,p,8)
        print(q,p,8,degree,num,peaks,format(gap,".6g"),format(err,".3g"),flush=True)
