"""Step 1 of the proof: a ball that contains the AB periodic orbit.

Unknowns are (x0, y0, T), with the orbit through (x0, y0, 27). We refine the
center with two Newton steps, then check the Krawczyk condition on a polydisc
of radius r = 2^-120. Writes orbit_box.pkl for cont_proof.py."""
import pickle
import time
from flint import arb, acb, acb_mat, ctx
from f004_guard import upper_max, require
from validated import vstep, upper

ctx.prec = 400
P = 70      # Taylor order per step
NST = 512   # steps per period


def mid(a):
    return acb(a.real.mid(), a.imag.mid())


def flow_point(S, h, n):
    for _ in range(n):
        S = vstep(S, h, P)
    return S


def G(v):
    """Return map minus identity, G(x0, y0, T) = Phi_T(x0, y0, 27) - (x0, y0, 27)."""
    x0, y0, T = v
    S = flow_point([x0, y0, acb(27)], T/NST, NST)
    return [S[0]-x0, S[1]-y0, S[2]-27], S


def jac_box(v, r):
    """Rigorous enclosure of DG over the polydisc of radius r around v."""
    rb = acb(arb(0, r), arb(0, r))
    S = [v[0]+rb, v[1]+rb, acb(27)]
    Vs = [[acb(1), acb(0), acb(0)], [acb(0), acb(1), acb(0)]]
    h = v[2]/NST
    for _ in range(NST):
        S, Vs = vstep(S, h, P, Vs)
    S, Vs = vstep(S, rb, P, Vs)   # last step, of size T - T~, in the disc of radius r
    f = [10*(S[1]-S[0]), 28*S[0]-S[1]-S[0]*S[2], S[0]*S[1]-(8*S[2])/3]
    J = acb_mat([[Vs[0][0]-1, Vs[1][0], f[0]],
                 [Vs[0][1], Vs[1][1]-1, f[1]],
                 [Vs[0][2], Vs[1][2], f[2]]])
    return J, S


# Starting point from the Rust code (256 bits).
v = [acb('-2.1473676319181161256476579948344263645391831266999760860089891831170582026739977'),
     acb('2.0780482114612494003174785797658123524324812520238360431240529163040681739845142'),
     acb('1.5586522107161747275678702092126960705284805489843590112654807893244897846458565')]

# 1) Refine the center. These Newton steps are not part of the proof; they
#    only move the center, using the midpoints of the validated flow.
t = time.time()
for it in range(2):
    g, _ = G(v)
    J, _ = jac_box(v, arb(2)**-300)
    Jm = acb_mat([[mid(J[i, j]) for j in range(3)] for i in range(3)])
    d = Jm.solve(acb_mat([[mid(g[0])], [mid(g[1])], [mid(g[2])]]))
    v = [mid(v[k]-d[k, 0]) for k in range(3)]
    print('newton', it, [float(upper(x).upper()) for x in g], time.time()-t, flush=True)

# 2) Krawczyk test: K(B) = p~ - Y G(p~) + (I - Y J(B)) (B - p~) must lie inside B.
r = arb(2)**-120
g, Send = G(v)
J, Sbox = jac_box(v, r)
Jm = acb_mat([[mid(J[i, j]) for j in range(3)] for i in range(3)])
Y = Jm.inv()
Y = acb_mat([[mid(Y[i, j]) for j in range(3)] for i in range(3)])
M = acb_mat([[(1 if i == j else 0) - sum((Y[i, k]*J[k, j] for k in range(3)), acb(0)) for j in range(3)] for i in range(3)])
rb = acb(arb(0, r), arb(0, r))
ok = True
normM = upper_max(sum((upper(M[i, j]) for j in range(3)), arb(0)) for i in range(3))
print('center p~ =', [c.real.str(40) for c in v], ' half-width r = 2^-120')
print('|G(p~)| <=', [upper(x).str(3) for x in g])
print('|Y G(p~)| <=', [upper(sum((Y[i, k]*g[k] for k in range(3)), acb(0))).str(3) for i in range(3)])
for i in range(3):
    # K_i - p~_i must have modulus below r
    Ki = -sum((Y[i, k]*g[k] for k in range(3)), acb(0)) + sum((M[i, j]*rb for j in range(3)), acb(0))
    print('component', i, 'sup|K-p~| <=', upper(Ki).str(5), ' r =', r.str(5), 'OK' if upper(Ki) < r else 'NO')
    ok = ok and upper(Ki) < r
print('||I-YJ(B)||_inf <=', normM.str(5))
require(ok and arb(2).sqrt()*normM < 1, "orbit Krawczyk inclusion/contraction failed")
require(all(c.real.is_exact() and c.imag.is_zero() for c in v), "orbit centre not exactly real")
require(v[2].real-r > 0, "period not positive")
# Transversality, and separation from equilibria at the certified phase.
x,y = [c+rb for c in v[:2]]
require((x*y-acb(72)).real < 0, "section not certified downward transverse")
print('KRAWCZYK OK')
print('x0 =', v[0].real.str(70))
print('y0 =', v[1].real.str(70))
print('T  =', v[2].real.str(70))
pickle.dump({'v': [(c.real.mid().str(130, radius=False)) for c in v], 'r_exp': 120}, open('orbit_box.pkl', 'wb'))
print('time', time.time()-t)
