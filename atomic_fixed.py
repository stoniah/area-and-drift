"""Two exact calculations for three fixed equal weights.

One uses the first variation in split exterior coordinates. The second uses
rational affine-shear interpolation and adds the Hessian correction to two
entries. The correction makes the 9 by 9 minor at most quadratic in epsilon.
"""
from fractions import Fraction as R
import sympy as sp
from atomic_triple_check import H, measure, determinant


def symbolic():
    C=sp.Matrix(H).inv()
    variables=sp.symbols('r w u v')
    r,w,u,v=variables
    eps=sp.symbols('eps')
    blocks=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        x,y=sp.zeros(3,1),sp.zeros(3,1)
        x[i],x[j],x[k]=4,r,w
        y[i],y[j],y[k]=-(r*u+w*v)/4,u,v
        g=(x+C*y).dot(x+C*y)+(C*y).dot(C*y)/9
        # Differentiate the full log area for the lower block shears.
        base=x[0]**2*x[1]**2
        q=g+eps*base/g
        tests=[]
        for a in range(3):
            for b in range(3):
                L=sp.zeros(3)
                L[a,b]=1
                dx=L*x
                dy=(L.trace()*sp.eye(3)-L.T)*y
                dg=2*((x+C*y).dot(dx+C*dy)+(C*y).dot(C*dy)/9)
                db=2*x[0]*x[1]*(dx[0]*x[1]+x[0]*dx[1])
                tests.append((dg+eps*(db*g-base*dg)/g**2)/(6*q))
        vals=[0,0,-3*H[j][i],-3*H[k][i]]
        D=sp.Matrix(tests).jacobian(variables).subs(dict(zip(variables,vals)))
        blocks.append(D)
    J=sp.Matrix.hstack(*blocks)
    assert J.subs(eps,0).rank()==8
    poly=sp.factor(J[:,:9].det())
    assert sp.simplify(poly-35*eps*(31008*eps+611)/43046721)==0
    print("Fixed-weight rank at zero",8)
    print("First nine columns determinant",poly)


def rational():
    sub=(5,6,7,9,10,11,13,14,15)
    cols=[]
    for i in range(3):
        z=[0,0,-3*H[(i+1)%3][i],-3*H[(i+2)%3][i]]
        q,m=measure(i,z)
        assert q==2
        for j in range(4):
            q1,m1=measure(i,[x+int(k==j) for k,x in enumerate(z)])
            q2,m2=measure(i,[x-int(k==j) for k,x in enumerate(z)])
            cols.append([((m1[k]-m2[k])*q-m[k]*(q1-q2))/(6*q*q) for k in sub])
    for e in (R(0),R(1),R(-1)):
        minor=[col[:] for col in cols[:9]]
        # 4^3 / (3*2^2) at the two affected shear/parameter pairs.
        minor[0][3]+=R(16,3)*e
        minor[5][1]+=R(16,3)*e
        assert determinant(minor)==35*e*(31008*e+611)/43046721
    print("Independent degree-two interpolation passed.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    rational()
    symbolic()
