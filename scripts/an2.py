"""How well t0, C and D are described as functions of one or two parameters.
Usage: python3 an2.py results/singularities_up_to_10_symbols.csv

Compares a curve in Im t0 (one parameter) with a smooth function of the real
point (|x|, z) under each singularity (two parameters). The two-parameter fits
are checked by 5-fold cross-validation, with whole orbits held out."""
import sys
import numpy as np

rows, orbit, orbit_id = [], [], {}
for line in list(open(sys.argv[1]))[1:]:
    p = line.strip().split(',')
    if len(p) >= 16:
        rows.append([float(v) for v in p[2:]])
        orbit.append(orbit_id.setdefault(p[0], len(orbit_id)))
a = np.array(rows)
orbit = np.array(orbit)
T, re_t0, im_t0, Cr, Ci, Dr, Di = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5], a[:, 6]
# real point under the singularity, folded by the symmetry (x, y) -> (-x, -y)
x, y, z = np.abs(a[:, 11]), a[:, 12]*np.sign(a[:, 11]), a[:, 13]
print('points', len(a))

# How thin is the set of points? Fit z, y and Im t0 as polynomials in |x|.
for name, v in [('z', z), ('y', y), ('Im t0', im_t0)]:
    for d in (5, 9):
        r = v-np.polyval(np.polyfit(x, v, d), x)
        print(' %s vs |x| deg %d rms %.2e' % (name, d, np.sqrt(np.mean(r**2))))


def monomials(u, w, d):
    """All u^i w^j with i + j <= d, one column each."""
    return np.array([u**i*w**j for i in range(d+1) for j in range(d+1-i)]).T


u = (x-x.mean())/x.std()
w = (z-z.mean())/z.std()
rng = np.random.default_rng(0)
fold = rng.integers(0, 5, orbit.max()+1)[orbit]  # every orbit goes to one fold

print('quantity | one-param curve in Im t0 (deg 7) | function of state (|x|,z), deg 4/6/8, 5-fold by orbit')
for name, v in [('Im t0', im_t0), ('Re C', Cr), ('Im C', Ci), ('Re D', Dr), ('Im D', Di)]:
    rms = []
    if name != 'Im t0':
        r = v-np.polyval(np.polyfit(im_t0, v, 7), im_t0)
        rms.append(np.sqrt(np.mean(r**2)))
    else:
        rms.append(np.nan)
    for d in (4, 6, 8):
        F = monomials(u, w, d)
        err = np.zeros_like(v)
        for k in range(5):
            train = fold != k
            coef, *_ = np.linalg.lstsq(F[train], v[train], rcond=None)
            err[~train] = v[~train]-F[~train]@coef
        rms.append(np.sqrt(np.mean(err**2)))
    print(' %-6s' % name, '  '.join('%.2e' % e for e in rms), ' (typical |value| %.3g)' % np.abs(v).mean())
