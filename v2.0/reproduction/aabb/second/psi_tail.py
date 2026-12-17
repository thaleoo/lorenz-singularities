# Rigorous tail bound for the Lorenz psi series (majorant argument, see README_proof.md)
from flint import arb, acb, acb_mat, ctx
from f004_guard import upper_max, require
import psi

def norm(p):
    s = arb(0)
    for k in range(p.degree()+1): s += arb(abs(p[k]).upper())
    return s

def consts():
    Vm, Vi, lam = psi.eig()
    nu = [sum((arb(abs(Vi[k,r]).upper()) for r in range(3)), arb(0)) for k in range(3)]
    Va = [[arb(abs(Vm[r,k]).upper()) for k in range(3)] for r in range(3)]
    return Va, nu, lam

def gamma(m, Va, nu, lam, real_n=False):
    n = arb(m+2)/2 if real_n else arb((m+2)//2)
    best = arb(0)
    for r in range(3):
        s = arb(0)
        for k in range(3):
            d = arb(abs(lam[k]-m)) - n
            assert d > 0
            s += Va[r][k]*nu[k]/d
        best = upper_max(best, s)  # arb max of upper bounds
    return arb(best.upper())

def majorant(P, Q, R, N, M):
    """y[m] upper bounds for |X_m| for -1<=m<=M; exact norms for m<=N, majorant recursion after."""
    Va, nu, lam = consts()
    y = {-1: upper_max(norm(P[0]), norm(Q[-1]), norm(R[-1]))}
    for m in range(0, N+1):
        y[m] = arb(upper_max(norm(P[m+1]), norm(Q[m]), norm(R[m])).upper())
    for m in range(N+1, M+1):
        S = 2*y[-1]*y[m-1]
        for j in range(1, m): S += y[j-1]*y[m-j-1]
        BF = upper_max(10*y[m-1], 28*y[m-2] + y[m-1] + S, (8*y[m-1])/3 + S)
        y[m] = arb((gamma(m, Va, nu, lam)*BF).upper())
    return y, (Va, nu, lam)

def induction_lhs(y, K1, K2, g1, G2):
    return upper_max(g1*10*K2, g1*(28 + (arb(8)/3+2*y[-1])*K2) + G2*K1)

def closed_form(y, M, cst, K2):
    """Find K1 with y_j <= K1 K2^j (0<=j<=M) and check induction for all m>M. Return K1 or None."""
    Va, nu, lam = cst
    K1 = arb(0)
    for j in range(0, M+1): K1 = upper_max(K1, y[j]/K2**j)
    K1 = arb(K1.upper())
    m1 = M+1
    # gamma_m nonincreasing in m (n_m <= (m+2)/2 bound, linear denominators) -> use real-n bound at M+1
    g1 = gamma(m1, Va, nu, lam, real_n=True)
    # (m-1)*gamma_m bound for all m>M: per-k monotone factors
    G2 = arb(0)
    for r in range(3):
        s = arb(0)
        for k in range(3):
            if lam[k] == 2:   f = 2*arb(M)/(M-5)       # 2(m-1)/(m-6), decreasing
            elif lam[k] == 0: f = 2*arb(M)/(M-1)       # 2(m-1)/(m-2), decreasing
            else:             f = arb(2)               # 2(m-1)/(m+4) < 2
            s += Va[r][k]*nu[k]*f
        G2 = upper_max(G2, s)
    lhs = induction_lhs(y, K1, K2, g1, G2)
    ok = lhs < K2*K2
    return (K1 if ok else None), g1, G2

def tail_bound(y, M, K1, K2, N, taumax, L):
    """Upper bound on sum_{k>N} y_k L^{n_k} |tau|^k (+ closed form beyond M). L=max(1,|u|) upper."""
    s = arb(0)
    for k in range(N+1, M+1):
        s += y[k]*L**((k+2)//2)*taumax**k
    q = K2*L.sqrt()*taumax
    assert q < 1
    s += K1*L*q**(M+1)/(1-q)
    return arb(s.upper())
