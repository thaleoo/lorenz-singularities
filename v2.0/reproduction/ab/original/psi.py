# Psi-series coefficients for Lorenz (sigma=10, rho=28, beta=8/3), Viswanath-Sahutoglu convention.
# X_m = (P_{m+1}, Q_m, R_m) polynomials in u = eta + C, D enters at m=2 along v1.
from flint import acb, acb_poly, arb, ctx
I = acb(0,1)
def q(a,b=1): return acb(a)/b

def eig():
    # columns: v1 (lambda=2), v2 (lambda=0), v3 (lambda=-3) of A_0
    V = [[I, 10*I, acb(-5)],
         [3*I/10, I, acb(1)],
         [acb(-1)/5, acb(1), -I]]
    from flint import acb_mat
    Vm = acb_mat(V); Vi = Vm.inv()
    return Vm, Vi, [2,0,-3]

def compute(N, D, dD=None):
    """Return dicts P,Q,R of acb_poly in u. If dD given (=1), also derivative wrt D (dual)."""
    Vm, Vi, lam = eig()
    Z = acb_poly([])
    P = {-1: acb_poly([2*I]), 0: acb_poly([71*I/9])}
    Q = {-2: acb_poly([-I/5]), -1: acb_poly([2*I])}
    R = {-2: acb_poly([acb(-1)/5]), -1: acb_poly([acb(17)/9])}
    # derivative wrt D
    dP = {k: Z for k in P}; dQ = {k: Z for k in Q}; dR = {k: Z for k in R}
    for m in range(0, N+1):
        F1 = -10*P[m]
        S2 = Z; S3 = Z; dS2 = Z; dS3 = Z
        for j in range(0, m+1):
            S2 += P[j]*R[m-j-1]; S3 += P[j]*Q[m-j-1]
            dS2 += dP[j]*R[m-j-1] + P[j]*dR[m-j-1]
            dS3 += dP[j]*Q[m-j-1] + P[j]*dQ[m-j-1]
        F2 = 28*P[m-1] - Q[m-1] - S2
        F3 = -acb(8)/3*R[m-1] + S3
        dF1 = -10*dP[m]; dF2 = 28*dP[m-1] - dQ[m-1] - dS2; dF3 = -acb(8)/3*dR[m-1] + dS3
        F = [F1,F2,F3]; dF=[dF1,dF2,dF3]
        xi=[]; dxi=[]
        for k in range(3):
            g = Vi[k,0]*F[0] + Vi[k,1]*F[1] + Vi[k,2]*F[2]
            dg = Vi[k,0]*dF[0] + Vi[k,1]*dF[1] + Vi[k,2]*dF[2]
            a = lam[k] - m
            if a != 0:
                s = Z; ds = Z; gj = g; dgj = dg; ap = acb(1)/a
                deg = max(g.degree(), dg.degree())
                for j in range(deg+1):
                    s -= ap*gj; ds -= ap*dgj
                    gj = gj.derivative(); dgj = dgj.derivative(); ap = ap/a
                xi.append(s); dxi.append(ds)
            elif m == 0:
                assert g.degree() <= 0
                xi.append(acb_poly([0, g[0]])); dxi.append(Z)
            else:  # m==2, k==0: xi = integral of g + const (const fixes D)
                gi = acb_poly([0] + [g[j]/(j+1) for j in range(g.degree()+1)])
                xi.append(gi); dxi.append(Z)
        if m == 0:
            # VS normalization: constant term of P_1 is zero (fixes C)
            rest = Vm[0,0]*xi[0][0] + Vm[0,2]*xi[2][0]
            c0 = -rest/Vm[0,1]
            xi[1] = xi[1] + acb_poly([c0])
        if m == 2:
            # VS normalization: constant term of P_3 equals i*D (defines D)
            rest = Vm[0,0]*xi[0][0] + Vm[0,1]*xi[1][0] + Vm[0,2]*xi[2][0]
            c2 = (I*D - rest)/Vm[0,0]
            xi[0] = xi[0] + acb_poly([c2])
            dxi[0] = dxi[0] + acb_poly([I/Vm[0,0]])
        X = []; dX = []
        for r in range(3):
            X.append(Vm[r,0]*xi[0] + Vm[r,1]*xi[1] + Vm[r,2]*xi[2])
            dX.append(Vm[r,0]*dxi[0] + Vm[r,1]*dxi[1] + Vm[r,2]*dxi[2])
        P[m+1], Q[m], R[m] = X
        dP[m+1], dQ[m], dR[m] = dX
    return P, Q, R, dP, dQ, dR
