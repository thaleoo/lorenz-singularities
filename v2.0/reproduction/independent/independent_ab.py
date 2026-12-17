#!/usr/bin/env python3
"""Independent nonvalidated Taylor integration and psi-series matching of AB."""
import json, mpmath as mp
mp.mp.dps=50
M=mp.mpf; I=mp.j
q0=[M('-2.147367631918116125647657994834426364539183126377307270606358273648286'),M('2.078048211461249400317478579765812352432481250078273367551283626639575'),M(27)]
T=M('1.558652210716174727567870209212696070528480548997243935889521578319020')
pref=[mp.mpc('0.585755147170878385787865302504','-0.171450100636820005333947684825'),mp.mpc('3.50300863917160996259639192012','-1.58968213818022752345086464974'),mp.mpc('29634.4219800576027067815747931','-472.388413872485443292406552602')]
def step(X,h,n):
    x,y,z=([a] for a in X)
    for k in range(n):
        xz=sum(x[j]*z[k-j] for j in range(k+1)); xy=sum(x[j]*y[k-j] for j in range(k+1))
        x.append(10*(y[k]-x[k])/(k+1)); y.append((28*x[k]-y[k]-xz)/(k+1)); z.append((xy-M(8)*z[k]/3)/(k+1))
    return [mp.polyval(a[::-1],h) for a in (x,y,z)]
def leg(X,delta,n):
    rem=delta; count=0
    while abs(rem)>0:
        hmag=min(abs(rem),M('.008'),M('.4')/(29+max(abs(v) for v in X)))
        if hmag==abs(rem): h=rem; rem=0
        else: h=rem/abs(rem)*hmag; rem-=h
        X=step(X,h,n); count+=1
    return X,count
A=mp.matrix([[-1,10,0],[M(1)/5,0,-2*I],[-I/5,2*I,0]])
def add(p,q):return [(p[k] if k<len(p) else 0)+(q[k] if k<len(q) else 0) for k in range(max(len(p),len(q)))]
def scale(p,a):return [a*v for v in p]
def mul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for j,a in enumerate(p):
        for k,b in enumerate(q):r[j+k]+=a*b
    return r
def coeff(N,D):
    P={-1:[2*I],0:[71*I/9]}; Q={-2:[-I/5],-1:[2*I]}; R={-2:[-M(1)/5],-1:[M(17)/9]}
    for m in range(N+1):
        sy=[0];sz=[0]
        for j in range(m+1):sy=add(sy,mul(P[j],R[m-j-1]));sz=add(sz,mul(P[j],Q[m-j-1]))
        F=[scale(P[m],-10),add(add(scale(P[m-1],28),scale(Q[m-1],-1)),scale(sy,-1)),add(scale(R[m-1],-M(8)/3),sz)]
        d=(m+2)//2;B=A-m*mp.eye(3)
        if m in (0,2):
            L=mp.matrix(3*(d+1));b=mp.matrix(3*(d+1),1)
            for k in range(d+1):
                for r in range(3):
                    row=3*k+r;b[row]=F[r][k] if k<len(F[r]) else 0
                    for c in range(3):L[row,3*k+c]=-B[r,c]
                    if k<d:L[row,3*(k+1)+r]=k+1
            for row in range(3*d,3*d+3):
                K=mp.matrix(L);rhs=mp.matrix(b)
                for j in range(K.cols):K[row,j]=0
                K[row,0]=1;rhs[row]=0 if m==0 else I*D
                try:sol=mp.lu_solve(K,rhs)
                except ZeroDivisionError:continue
                if mp.norm(L*sol-b,mp.inf)<M('1e-35'):break
            else:raise RuntimeError('resonance system inconsistent')
            vals=[[sol[3*k+r] for k in range(d+1)] for r in range(3)]
        else:
            vals=[[mp.mpc(0) for _ in range(d+1)] for _ in range(3)];nxt=mp.matrix([0,0,0]);Bi=B**-1
            for k in range(d,-1,-1):
                f=mp.matrix([F[r][k] if k<len(F[r]) else 0 for r in range(3)])
                now=Bi*((k+1)*nxt-f)
                for r in range(3):vals[r][k]=now[r]
                nxt=now
        P[m+1],Q[m],R[m]=vals
    return P,Q,R
def eval_series(p,t,N):
    t0,C,D=p;s=t-t0;u=mp.log(-I*s)+C
    return mp.matrix([sum(mp.polyval(a[::-1],u)*s**k for k,a in dic.items()) for dic in coeff(N,D)])
def fmt(v):return mp.nstr(v,35)
def main():
    out={'method':'mpmath Taylor and direct coefficient recurrence, nonvalidated','decimal_precision':mp.mp.dps}
    orbit,n=leg(q0,T,36);out['period_return_max_error']=fmt(max(abs(orbit[k]-q0[k]) for k in range(3)));out['period_steps']=n
    a=M('.5857551');real,n=leg(q0,a,36);out['real_steps']=n
    P,Q,R=coeff(3,pref[2]);out['P1']=[fmt(x) for x in P[1]];out['P3']=[fmt(x) for x in P[3]]
    assert abs(P[1][1]+I*M(9880)/81)<M('1e-35');assert abs(P[3][1]+I*M(96356411)/6561)<M('1e-35');assert abs(P[3][2]+I*M(2736760)/6561)<M('1e-35')
    out['matching']=[]
    for b in ['.1614501','.1624501']:
        t=mp.mpc(a,-M(b));X,n=leg([mp.mpc(v) for v in real],-I*M(b),36);N=28
        def f(t0,C,D):return eval_series([t0,C,D],t,N)-mp.matrix(X)
        p=mp.findroot(f,tuple(pref),tol=M('1e-38'),maxsteps=5)
        out['matching'].append(dict(t=fmt(t),steps=n,state=[fmt(x) for x in X],N=N,t0=fmt(p[0]),C=fmt(p[1]),D=fmt(p[2]),imag_D=fmt(p[2].imag),residual=fmt(mp.norm(f(*p),mp.inf)),difference_from_reference=fmt(abs(p[2]-pref[2]))))
    print(json.dumps(out,indent=2));open('independent_ab.json','w').write(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
