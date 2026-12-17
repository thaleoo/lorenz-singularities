"""Independent exact symbolic check of low-order Lorenz psi recurrence."""
import json
import sympy as s
from pathlib import Path
I=s.I; u,D=s.symbols('u D'); R=s.Rational
A=s.Matrix([[-1,10,0],[R(1,5),0,-2*I],[-I/5,2*I,0]])
V=s.Matrix([[I,10*I,-5],[3*I/10,I,1],[-R(1,5),1,-I]])
lam=[2,0,-3]; Vi=V.inv(); E=lambda x:s.expand(x)
assert A*V==V*s.diag(*lam)
P={-1:2*I,0:71*I/9}; Q={-2:-I/5,-1:2*I}; Z={-2:-R(1,5),-1:R(17,9)}
checks=[]
for m in range(7):
    F=s.Matrix([-10*P[m],28*P[m-1]-Q[m-1]-sum(P[j]*Z[m-j-1] for j in range(m+1)), -R(8,3)*Z[m-1]+sum(P[j]*Q[m-j-1] for j in range(m+1))]).applyfunc(E)
    g=(Vi*F).applyfunc(E); xi=[]
    for k,l in enumerate(lam):
        a=l-m
        if a==0: xi.append(s.integrate(g[k],u))
        else:
            # Finite inverse of d/du-a on polynomial space, evaluated independently in exact arithmetic.
            deg=s.Poly(g[k],u).degree()
            xi.append(E(-sum(s.diff(g[k],u,j)/a**(j+1) for j in range(int(deg)+1))) if g[k]!=0 else 0)
    X=(V*s.Matrix(xi)).applyfunc(E)
    if m in (0,2):
        k=lam.index(m); target=0 if m==0 else I*D
        X=(X+V[:,k]*(target-X[0].subs(u,0))/V[0,k]).applyfunc(E)
    assert (X.diff(u)-(A-m*s.eye(3))*X-F).applyfunc(E)==s.zeros(3,1)
    assert all(s.Poly(v,u).degree() <= (m+2)//2 for v in X)
    P[m+1],Q[m],Z[m]=X
    checks.append({'m':m,'recurrence':'PASS','degrees':[str(s.Poly(v,u).degree()) for v in X]})
assert E(P[1]+R(9880,81)*I*u)==0
assert E(P[3]-(I*D-R(96356411,6561)*I*u-R(2736760,6561)*I*u*u))==0
# Derivatives at resonant order must agree with the stated eigenvector.
assert s.Matrix([P[3],Q[2],Z[2]]).diff(D)==V[:,0]
# Direct coefficient comparison with original three ODEs (separate from matrix recurrence).
for n in range(-2,6):
    if n+1 in P:
        assert E((n+1)*P[n+1]+s.diff(P[n+1],u)-10*(Q.get(n,0)-P.get(n,0)))==0
for n in range(-3,6):
    if n+1 not in Q: continue
    yz=sum(p*Z.get(n-j,0) for j,p in P.items())
    xy=sum(p*Q.get(n-j,0) for j,p in P.items())
    assert E((n+1)*Q[n+1]+s.diff(Q[n+1],u)-28*P.get(n,0)+Q.get(n,0)+yz)==0
    assert E((n+1)*Z[n+1]+s.diff(Z[n+1],u)+R(8,3)*Z.get(n,0)-xy)==0
out={'status':'PASS_EXACT_LOW_ORDER_ONLY','sympy':s.__version__,'eigenbasis':'PASS','normalization_P1_P3':'PASS','D_derivative_resonant_order':'PASS','direct_ODE_coefficients':'PASS','orders':checks,'P1':str(P[1]),'P3':str(P[3])}
Path(__file__).with_name('exact_recurrence.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
