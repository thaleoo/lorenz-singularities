# Rigorous (ball arithmetic) Taylor integration of the Lorenz system in complex time.
# Truncation error bounded with the scalar majorant W' = 29 W + W^2 (and U' = (29+2W)U for the
# variational equations); see notes in README_proof.md.
from flint import arb, acb, ctx
from f004_guard import upper_max, require

def coeffs(S, p):
    x=[S[0]]; y=[S[1]]; z=[S[2]]
    for k in range(p):
        sxz = acb(0); sxy = acb(0)
        for i in range(k+1):
            sxz += x[i]*z[k-i]; sxy += x[i]*y[k-i]
        x.append(10*(y[k]-x[k])/(k+1))
        y.append((28*x[k]-y[k]-sxz)/(k+1))
        z.append((sxy-(8*z[k])/3)/(k+1))
    return x,y,z

def vcoeffs(x,y,z,V,p):
    dx=[V[0]]; dy=[V[1]]; dz=[V[2]]
    for k in range(p):
        a=acb(0); b=acb(0)
        for i in range(k+1):
            a += dx[i]*z[k-i] + x[i]*dz[k-i]
            b += dx[i]*y[k-i] + x[i]*dy[k-i]
        dx.append(10*(dy[k]-dx[k])/(k+1))
        dy.append((28*dx[k]-dy[k]-a)/(k+1))
        dz.append((b-(8*dz[k])/3)/(k+1))
    return dx,dy,dz

def horner(c,h):
    s=c[-1]
    for a in reversed(c[:-1]): s=s*h+a
    return s

def upper(a):
    return arb(abs(a).upper())

def tail_W(W0, r, p, U0=None):
    """Upper bounds for sum_{k>p} w_k r^k (and u_k r^k) of the majorants. r=|h| upper bound."""
    w=[W0]; u=[U0] if U0 is not None else None
    for k in range(p):
        s=arb(0)
        for i in range(k+1): s+=w[i]*w[k-i]
        w.append((29*w[k]+s)/(k+1))
        if u is not None:
            s2=arb(0)
            for i in range(k+1): s2+=w[i]*u[k-i]
            u.append((29*u[k]+2*s2)/(k+1))
    e=(29*r).exp()
    den = 29 + W0 - W0*e
    if not den > 0: raise ValueError('step beyond majorant radius')
    Wr = 29*W0*e/den
    part = sum((w[k]*r**k for k in range(p+1)), arb(0))
    tw = upper(Wr - part)
    if u is None: return tw
    Ur = U0*(Wr/W0)**2*(-29*r).exp()
    partu = sum((u[k]*r**k for k in range(p+1)), arb(0))
    return tw, upper(Ur - partu)

def inflate(a, e):
    return a + acb(arb(0,e), arb(0,e))

def vstep(S, h, p, Vs=None):
    """One validated step of size h (acb ball allowed). S: list of 3 acb. Vs: list of columns (3 acb each)."""
    x,y,z = coeffs(S,p)
    W0 = upper_max(upper(c) for c in S)
    r = upper(h)
    if Vs is None:
        E = tail_W(W0, r, p)
        return [inflate(horner(c,h),E) for c in (x,y,z)]
    U0 = upper_max(upper(c) for V in Vs for c in V)
    E, EU = tail_W(W0, r, p, U0)
    S2=[inflate(horner(c,h),E) for c in (x,y,z)]
    V2=[]
    for V in Vs:
        dx,dy,dz = vcoeffs(x,y,z,V,p)
        V2.append([inflate(horner(c,h),EU) for c in (dx,dy,dz)])
    return S2, V2

def safe_h(S, frac):
    """Step length frac * (majorant radius) as a float."""
    W0 = float(upper_max(upper(c) for c in S).upper())
    import math
    return frac*math.log((29+W0)/W0)/29
