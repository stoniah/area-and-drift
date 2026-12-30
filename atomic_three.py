"""Exact three-plane variant and transversality probe. Requires SymPy."""
import sympy as sp

def run(H,a):
    C=H.inv()
    alpha=sp.Rational(a-2,2*(a-1)**2)
    r,w,u,v=variables=sp.symbols('r w u v')
    J=[]
    M=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        x,y=sp.zeros(3,1),sp.zeros(3,1)
        x[i],x[j],x[k]=a,r,w
        y[i],y[j],y[k]=-(r*u+w*v)/a,u,v
        p=x+C*y
        q=C*p+C*C*y*alpha
        N=p*x.T-y*q.T+(q.dot(y))*sp.eye(3)
        sub=dict(zip(variables,[0,0,-(a-1)*H[j,i],-(a-1)*H[k,i]]))
        d=(x.dot(p)+q.dot(y))
        D=(N/d).reshape(9,1).jacobian(variables)
        J.append(D.subs(sub)/3)
        def skew(m,n):
            return sp.Matrix([[0,*list(m)],[-m[0],0,n[2],-n[1]],
                              [-m[1],-n[2],0,n[0]],[-m[2],n[1],-n[0],0]])
        T=(skew(p,q)*skew(x,y).T/d).subs(sub)
        assert T*T==T and T.trace()==2 and x.dot(y).subs(sub)==0
        assert T[1:,1:]==(N/d).subs(sub)
        M.append(T)
    assert sum(M,sp.zeros(4))/3==sp.diag(2,0,0,0)
    L=sp.Matrix.hstack(*J)
    weights=[(P-M[-1])[1:,1:].reshape(9,1) for P in M[:2]]
    R=sp.Matrix.hstack(L,*weights)
    print("Rank 1 mean checked. Ranks of Jacobian with fixed and variable weights",L.rank(),R.rank())
    if H[0,2]==2 and a==4:
        assert (L.rank(),R.rank())==(8,9)
        assert R[:,list(range(8))+[12]].det()==sp.Rational(455,459165024)
    if R.rank()==9:
        piv=R.rref()[1]
        print("Columns",piv,"determinant",R[:,piv].det())

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    run(sp.Matrix([[0,1,2],[1,0,3],[2,3,0]]),4)
    run(sp.ones(3)-sp.eye(3),4)
    run(sp.ones(3)-sp.eye(3),3)
