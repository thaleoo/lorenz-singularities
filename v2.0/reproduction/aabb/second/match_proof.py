"""Step 3 of the proof: Krawczyk test for (t0, C, D) of the AB singularity.

The unknowns solve psi(t*; t0, C, D) = x(t*), with x(t*) enclosed by
cont_proof.py. The psi series is summed exactly up to N terms and the rest is
bounded with the majorant of psi_tail.py. A box that passes the test contains
the true (t0, C, D), so the printed interval for Im D excludes 0."""
import pickle, time, sys
from flint import arb, acb, acb_mat, acb_poly, ctx
from f004_guard import upper_max, require
import psi, psi_tail
ctx.prec = 480
I = acb(0,1)
N = 70          # psi terms summed exactly
M = 1500        # majorant computed term by term up to M, closed form beyond
K2 = arb(60)    # geometric rate in the tail bound
d = pickle.load(open('xstar.pkl','rb'))
Xs = [acb(arb(a), arb(b)) for a,b in d['S_arb']]   # rigorous enclosure of x(t*) from cont_proof.py
for i, X in enumerate(Xs): print('x(t*) component', i, 'radii', X.real.rad().str(3), X.imag.rad().str(3))
tstar = acb(arb(0), arb('-0.1555997'))
def mid(a): return acb(a.real.mid(), a.imag.mid())
def disc(r): return acb(arb(0,r), arb(0,r))

def series(tau, C, coef):
    """Truncated psi sums and their partials w.r.t. tau, C, D. coef = (P,Q,R,dP,dQ,dR)."""
    P,Q,R,dP,dQ,dR = coef
    u = (-I*tau).log() + C
    out=[]
    for A, dA, lo, hi in ((P,dP,-1,N+1),(Q,dQ,-2,N),(R,dR,-2,N)):
        v=acb(0); vt=acb(0); vC=acb(0); vD=acb(0)
        for mm in range(lo, hi+1):
            a = A[mm](u); ap = A[mm].derivative()(u); da = dA[mm](u)
            tp = tau**mm
            v += a*tp; vC += ap*tp; vD += da*tp
            vt += (mm*a + ap)*tau**(mm-1)
        out.append((v, vt, vC, vD))
    return out

def tailsup(tau, C, D, label=None):
    """Rigorous sup over the given balls of |tail| (same bound for x,y,z components)."""
    coef = psi.compute(N, D)
    y, cst = psi_tail.majorant(coef[0],coef[1],coef[2],N,M)
    K1, g1, G2 = psi_tail.closed_form(y, M, cst, K2)
    assert K1 is not None
    require((-I*tau).real > 0, "tail domain not certified inside right half-plane")
    u = (-I*tau).log() + C
    L = upper_max(arb(1), arb(abs(u).upper()))
    tm = arb(abs(tau).upper())
    tb = psi_tail.tail_bound(y, M, K1, K2, N, tm, L)
    if label: print('tail on', label, ': |tau| <=', tm.str(5), ' L = max(1,|u|) <=', L.str(5),
                    ' q = K2 sqrt(L) |tau| <=', arb((K2*L.sqrt()*tm).upper()).str(5), ' bound', tb.str(3))
    return tb*upper_max(arb(1), tm)

def G_point(p):
    t0, C, D = p
    tau = tstar - t0
    coef = psi.compute(N, D)
    s = series(tau, C, coef)
    tb = tailsup(tau, C, D)
    return [s[i][0] + disc(tb) - Xs[i] for i in range(3)], tb

def J_box(p, r, rho):
    t0, C, D = p
    B = [p[i] + disc(r[i]) for i in range(3)]
    tau = tstar - B[0]
    coef = psi.compute(N, B[2])
    s = series(tau, B[1], coef)
    # Cauchy bounds for tail derivatives on enlarged polydisc
    Be = [p[i] + disc(r[i]+rho[i]) for i in range(3)]
    ts = tailsup(tstar - Be[0], Be[1], Be[2], 'enlarged box' if r[0] > 0 else None)
    dt = [ts/rho[0], ts/rho[1], ts/rho[2]]
    J = acb_mat([[ -s[i][1] + disc(dt[0]), s[i][2] + disc(dt[1]), s[i][3] + disc(dt[2])] for i in range(3)])
    return J, ts

if __name__ == '__main__':
    t_start = time.time()
    p = [acb('0', '-0.1645996972930292756601376151'), acb('3.5076631615120762717239088516e0', '-1.587414230462789881447863717'), acb('2.9756218917025072971371135633e4', '-422.9037147202664929835156020')]
    # Newton refinement (non-rigorous, midpoints only)
    for it in range(4):
        g, tb = G_point(p)
        J, _ = J_box(p, [arb(0)]*3, [arb('1e-3'), arb('0.05'), arb(100)])
        Jm = acb_mat([[mid(J[i,j]) for j in range(3)] for i in range(3)])
        dlt = Jm.solve(acb_mat([[mid(g[0])],[mid(g[1])],[mid(g[2])]]))
        p = [mid(p[k]-dlt[k,0]) for k in range(3)]
        print('newton', it, [float(abs(mid(x)).mid()) for x in g], 'tail', float(tb), flush=True)
    g, tb = G_point(p)
    print('|G(p~)| <=', [arb(abs(x).upper()).str(3) for x in g], 'tail sup', tb.str(3))
    tailsup(tstar - p[0], p[1], p[2], 'center p~')
    coef0 = psi.compute(N, p[2])
    y0, cst0 = psi_tail.majorant(coef0[0], coef0[1], coef0[2], N, M)
    K1, g1, G2 = psi_tail.closed_form(y0, M, cst0, K2)
    print('tail constants: N =', N, 'M =', M, 'K2 =', K2.str(3), 'K1 =', K1.str(5), 'gamma_{M+1} <=', g1.str(5),
          'sup_m (m-1) gamma_m <=', G2.str(5), 'y_{-1} =', y0[-1].str(5))
    print('induction: max(10 g K2, g(28 + (8/3 + 2 y_{-1}) K2) + G2 K1) =',
          psi_tail.induction_lhs(y0, K1, K2, g1, G2).str(5), '<  K2^2 =', (K2*K2).str(5))
    print('K1 = max_{0<=j<=M} y_j / K2^j is attained at j =', max(((y0[j]/K2**j).upper(), j) for j in range(0, M+1))[1], '; induction runs for m >= M+1 =', M+1)
    rho = [arb('2e-4'), arb('0.01'), arb(10)]
    J0, _ = J_box(p, [arb(0)]*3, rho)
    J0m = acb_mat([[mid(J0[i,j]) for j in range(3)] for i in range(3)])
    Y0 = J0m.inv()
    YG = [arb(abs(sum((mid(Y0[i,k])*g[k] for k in range(3)), acb(0))).upper()) for i in range(3)]
    print('|Y G| <=', [x.str(3) for x in YG])
    fac = arb(sys.argv[1]) if len(sys.argv)>1 else arb(100)
    r = [arb((fac*x).upper()) for x in YG]
    require(all(x > 0 and x.is_exact() for x in r), "invalid matching radii")
    require(all(c.real.is_exact() and c.imag.is_exact() for c in p), "matching centre not exact")
    J, ts = J_box(p, r, rho)
    print('tail sup on enlarged box', ts.str(3))
    for i,lab in enumerate(['t0','C','D']):
        print('center', lab, '=', p[i].str(45), ' half-width r =', r[i].str(5), ' Cauchy margin rho =', rho[i].str(3))
    Jm = acb_mat([[mid(J[i,j]) for j in range(3)] for i in range(3)])
    Y = Jm.inv(); Y = acb_mat([[mid(Y[i,j]) for j in range(3)] for i in range(3)])
    Mx = [[(1 if i==j else 0) - sum((Y[i,k]*J[k,j] for k in range(3)), acb(0)) for j in range(3)] for i in range(3)]
    print('|Y G(p~)| <= (final Y)', [arb(abs(sum((Y[i,k]*g[k] for k in range(3)), acb(0))).upper()).str(3) for i in range(3)])
    ok = True
    for i in range(3):
        Ki = -sum((Y[i,k]*g[k] for k in range(3)), acb(0)) + sum((Mx[i][j]*disc(r[j]) for j in range(3)), acb(0))
        sup = arb(abs(Ki).upper())
        print('component', i, 'sup|K-p~| =', sup.str(5), ' r =', r[i].str(3), 'OK' if sup < r[i] else 'NO')
        ok = ok and (sup < r[i])
    # scaled infinity norm of I - Y J(B):  max_i sum_j |M_ij| r_j / r_i
    nrm = upper_max(sum((arb(abs(Mx[i][j]).upper())*r[j]/r[i] for j in range(3)), arb(0)) for i in range(3))
    print('scaled ||I - Y J(B)|| <=', nrm.str(5))
    require(ok and arb(2).sqrt()*nrm < 1, "matching Krawczyk inclusion/contraction failed")
    d_im = p[2].imag + arb(0,r[2])
    require(d_im < 0, "Im D not rigorously negative")
    # Compare against the exact decimal printed in the manuscript, not only against zero.
    target = arb('-422.90371472026649298')
    delta = -p[0].imag + arb(0,r[0])
    require(delta > arb('0.1645996972929') and delta < arb('0.1645996972932'), "AABB distance not enclosed near expected value")
    require(not delta.contains(arb('0.1636066901')), "old distance not excluded for this selected singularity")
    import json
    with open('f004_certificate.json','w') as fh:
        json.dump({'centres': [[c.real.str(140),c.imag.str(140)] for c in p],
                   'halfwidths': [x.str(140) for x in r],
                   'ImD': d_im.str(140), 'scaled_complex_norm_upper': nrm.str(140),
                   'published_ImD_error_upper': abs(d_im-target).upper().str(140),
                   'distance': delta.str(140), 'N': N, 'M': M, 'tstar': tstar.str(140), 'status':'PASS'},fh,indent=2)
    print('KRAWCZYK OK')
    labels = ['t0','C','D']
    for i in range(3):
        b = p[i] + disc(r[i])
        print(labels[i], '=', b.str(25))
    print('Im D in', (p[2].imag + arb(0, r[2])).str(20))
    print('time', time.time()-t_start)
