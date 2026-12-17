"""Step 2 of the proof: enclosure of x(t*) at t* = 0.5857551 - 0.1614501 i.

Starts from the orbit box of orbit_proof.py and integrates with validated
Taylor steps, first along the real axis to Re t*, then down to t*.
Writes xstar.pkl for match_proof.py."""
import pickle
import time
from flint import arb, acb, ctx
from validated import vstep, safe_h, upper

ctx.prec = 480
P = 80   # Taylor order per step

d = pickle.load(open('orbit_box.pkl', 'rb'))
r = arb(2)**-d['r_exp'] + arb(2)**-300
rb = acb(arb(0, r), arb(0, r))
x0 = acb(arb(d['v'][0]))
y0 = acb(arb(d['v'][1]))
S = [x0+rb, y0+rb, acb(arb(d['z0'])+arb(0,arb(2)**-300))]
tstar = acb(arb(0), arb('-0.1545997'))   # decimal parsed into a ball of width ~2^-400


def leg(S, a, b, frac=0.3, hmax=0.004):
    """Integrate along the segment from a to b. Returns the state and the number of steps."""
    if a == b: return S, 0
    t = a
    n = 0
    while True:
        rem = b - t
        hs = min(safe_h(S, frac), hmax)
        if float(abs(rem).mid()) <= hs:
            S = vstep(S, rem, P)
            n += 1
            return S, n
        dirn = rem/abs(rem)
        h = acb(dirn.real.mid(), dirn.imag.mid())*arb(hs)
        h = acb(h.real.mid(), h.imag.mid())
        S = vstep(S, h, P)
        t = t + h
        n += 1


t0 = time.time()
S, n1 = leg(S, acb(0), acb(tstar.real))
print('real leg steps', n1, [float(upper(c).upper()) for c in S], 'radii', [float(c.rad()) for c in S], flush=True)
S, n2 = leg(S, acb(tstar.real), tstar)
print('vertical leg steps', n2)
for c in S:
    print(c.str(30), ' rad', float(c.rad()))
# arb.str() prints a ball that contains the original one (radius rounded
# outward), so parsing these strings back gives a rigorous enclosure of x(t*).
pickle.dump({'S_arb': [(c.real.str(140), c.imag.str(140)) for c in S],
             'S_str': [c.str(140) for c in S]}, open('xstar.pkl', 'wb'))
print('time', time.time()-t0)
