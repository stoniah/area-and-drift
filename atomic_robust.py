"""Exact lower-block Jacobian for four independent plane charts. SymPy 1.14."""
from itertools import product
import sympy as sp

def derivative(a, reciprocals, alpha):
    variables = sp.symbols("r w u v")
    r,w,u,v = variables
    x = sp.Matrix([a,r,w])
    y = sp.Matrix([-(r*u+w*v)/a,u,v])
    C = sp.diag(*[sp.Rational(1,j) for j in reciprocals])
    p = x+C*y
    q = C*p+alpha*C*C*y
    Q = x.dot(p)+q.dot(y)
    N = p*x.T-y*q.T+q.dot(y)*sp.eye(3)
    D = (N/Q).reshape(9,1).jacobian(variables)
    mean = sp.zeros(3)
    cols = []
    for b,c in product((-1,1), repeat=2):
        vals = [a*b,a*c,-(a-1)*reciprocals[1]*b,-(a-1)*reciprocals[2]*c]
        at = dict(zip(variables, vals))
        assert x.dot(y).subs(at)==0 and Q.subs(at)==3*sp.Rational(a,2)
        mean += (N/Q).subs(at)/4
        cols.append(D.subs(at)/4)
    assert mean==sp.zeros(3)
    return sp.Matrix.hstack(*cols)

if __name__=="__main__":
    J0 = derivative(3,(1,1,-2),sp.Rational(1,8))
    J = derivative(4,(1,2,-3),sp.Rational(1,9))
    print("ranks",J0.rank(),J.rank())
    d = J[:,:9].det()
    print("first nine columns determinant",d)
    assert J0.rank()==7 and J.rank()==9 and d*24**9==-sp.Rational(1331200,729)
