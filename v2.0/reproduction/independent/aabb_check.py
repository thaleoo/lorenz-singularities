"""Nonvalidated independent numerical check of the AABB candidate, pinned source row."""
import json, mpmath as mp
from independent_ab import leg,eval_series,fmt,M,I
mp.mp.dps=50
q0=[M('15.93763794369774282'),M('13.84054855135712572'),M('39.16070419577350495')]
T=M('3.0842767758220532451456334619')
ref=[mp.mpc(0,'-0.16459969729302927566013761512'),mp.mpc('3.5076631615120762717239088516','-1.5874142304627898814478637166'),mp.mpc('29756.218917025072971371135633','-422.90371472026649298351560200')]
end,n=leg(q0,T/2,36); out={'source_commit':'724c98dc72b531e099ac853fd335910c32095965','method':'nonvalidated Taylor / direct psi recurrence','seed':[fmt(x) for x in q0], 'half_period_return_max_error':fmt(max(abs(end[i]-([-q0[0],-q0[1],q0[2]])[i]) for i in range(3))), 'matches':[]}
for b in ['0.1545997','0.1555997']:
 t=-I*M(b); X,n=leg([mp.mpc(x) for x in q0],t,36)
 def f(t0,C,D):return eval_series([t0,C,D],t,28)-mp.matrix(X)
 p=mp.findroot(f,tuple(ref),tol=M('1e-38'),maxsteps=7)
 out['matches'].append({'tstar':fmt(t),'steps':n,'t0':fmt(p[0]),'C':fmt(p[1]),'D':fmt(p[2]),'residual':fmt(mp.norm(f(*p),mp.inf))})
print(json.dumps(out,indent=2));open('aabb_check.json','w').write(json.dumps(out,indent=2)+'\n')
