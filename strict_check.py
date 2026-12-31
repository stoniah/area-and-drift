"""Independent exact checks for the three- and four-plane examples (SymPy 1.14)."""
import sympy as sp

if not __debug__:
    raise RuntimeError("Run without -O")

t, u, c, d, v, a, delta, s, h, w, z, b = sp.symbols("t u c d v a delta s h w z b")
Y = c*c+d*d
g = 1+delta*t*t+(sp.Rational(1,2)+t*t)*Y+u*v-(a+t**4)*v**2/2-v**4/4
U = (a+t**4)*v+v**3
assert sp.expand(g.diff(v)-u+U) == 0
coords = (t,u,c,d)
direction = sp.Matrix([s,h,w,z])
grad = sp.Matrix([g.diff(x) for x in coords])
mixed = grad.diff(v)
constrained = sp.hessian(g,coords)-mixed*mixed.T/g.diff(v,2)
test = (direction.T*constrained*direction)[0]
claimed = ((2*delta+2*Y-6*t*t*v*v)*s*s+8*t*s*(c*w+d*z)
           +(1+2*t*t)*(w*w+z*z)+(h-4*t**3*v*s)**2/(a+t**4+3*v**2))
assert sp.cancel(test-claimed) == 0


def chart(t,u,c,d):
    return sp.Matrix([[t+u,c+d],[c-d,t-u]])


X = chart(*coords)
H = chart(*direction)
I = sp.eye(2)
N = chart(*grad).T/2
assert sp.expand((N*H).trace()-grad.dot(direction)) == 0
assert sp.expand(4*N.det()-(grad[0]**2-grad[1]**2-grad[2]**2+grad[3]**2)) == 0
print("Verified implicit Hessian, trace convention and simple support determinant")

# Differentiate bottom row applied to the kernel columns (-b I, I)
# at the third graph. Work before eliminating v.
B = N/g
bottom = X*B-b*(X-X*B*X)
third = {u:0,c:0,d:0,v:0}
g0 = 1+delta*t*t
b0 = -delta*t/g0
for x,db in zip((u,c,d),(1/(a+t**4),1+2*t*t,-1-2*t*t)):
    derivative = bottom.diff(x)
    if x == u:
        derivative += bottom.diff(v)/(a+t**4)
    derivative = derivative.subs(third).subs(t,-t)
    target = b0-b-2*t*b0*b-t*(1-t*b)*db/(2*g0)
    assert all(sp.cancel(e)==0 for e in derivative-target*X.diff(x))
print("Verified all three columns of the traceless Schur derivative")

# No root-finding is needed. Compute the projection directly at the
# endpoints of both intermediate-value arguments, in exact arithmetic.
tau = sp.Rational(1,10**8)


def projection(T,V):
    subs = {t:T, v:V, c:0, d:0, a:tau**6, delta:tau**10}
    subs[u] = U.subs(subs)
    x, j = X.subs(subs), B.subs(subs)
    p = I.col_join(x)*((I-j*x).row_join(j))
    assert p*p == p and p.trace()==2
    return p


Q = projection(-tau,0)
for V in [0,tau**3]:
    P = (projection(tau,V)+projection(tau,-V))/2
    L = P[2,0]
    assert tau/2 < L < 2*tau
    avg3 = (P*(-Q[2,0])+L*Q)/(L-Q[2,0])
    avg4 = (P+(projection(-tau,V)+projection(-tau,-V))/2)/2
    for m in (avg3,avg4):
        assert m[2:,:2] == sp.zeros(2) and m[2:,2:] == I*m[2,2]
        assert m[:2,:2] == I*(1-m[2,2])
        assert (m[2,2]>0 if V==0 else m[2,2]<0)
    assert avg4[:2,2:] == sp.zeros(2)
    print("Both lower right scalar entries", "positive" if V==0 else "negative")
