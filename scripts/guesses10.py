"""Rough starting points for all periodic orbits with up to KMAX symbols, from
close returns of a long trajectory on the section z = 27 (upward crossings,
A: x < 0, B: x > 0). Keeps the 3 closest returns per orbit, skips mirror
images (A <-> B swap gives the same singularities)."""
import sys

KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10
NSTEPS = int(sys.argv[2]) if len(sys.argv) > 2 else 20_000_000
def f(x, y, z):
    return 10*(y-x), 28*x-y-x*z, -8/3*z+x*y

# RK4 from (1, 1, 1), recording every upward crossing of z = 27 as (t, x, y)
h = 2e-3
x, y, z = 1.0, 1.0, 1.0
t = 0.0
cr = []
for i in range(NSTEPS):
    k1 = f(x, y, z)
    k2 = f(x+h/2*k1[0], y+h/2*k1[1], z+h/2*k1[2])
    k3 = f(x+h/2*k2[0], y+h/2*k2[1], z+h/2*k2[2])
    k4 = f(x+h*k3[0], y+h*k3[1], z+h*k3[2])
    nx = x+h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0])
    ny = y+h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
    nz = z+h/6*(k1[2]+2*k2[2]+2*k3[2]+k4[2])
    if i > 5000 and z < 27 <= nz:   # skip the transient
        a = (27-z)/(nz-z)
        cr.append((t+a*h, x+a*(nx-x), y+a*(ny-y)))
    x, y, z = nx, ny, nz
    t += h

sym = ''.join('A' if c[1] < 0 else 'B' for c in cr)
def canon(w): return min(w[i:]+w[:i] for i in range(len(w)))
def swap(w): return w.translate(str.maketrans('AB', 'BA'))

# For each word of length k, keep the closest returns after k crossings
best = {}
for k in range(2, KMAX+1):
    for i in range(len(cr)-k):
        w = sym[i:i+k]
        # skip words with a single symbol and powers of a shorter word
        if 'A' not in w or 'B' not in w: continue
        if any(k % p == 0 and w == w[:p]*(k//p) for p in range(1, k)): continue
        d = abs(cr[i+k][1]-cr[i][1])+abs(cr[i+k][2]-cr[i][2])
        cw = canon(w)
        lst = best.setdefault(cw, [])
        lst.append((d, cr[i][1], cr[i][2], cr[i+k][0]-cr[i][0]))
        if len(lst) > 12:
            lst.sort(); del lst[3:]

# Print the 3 closest returns per word, one word per mirror pair
done = set()
for w in sorted(best, key=lambda w: (len(w), w)):
    m = canon(swap(w))
    if m in done: continue
    done.add(w)
    for d, x0, y0, T in sorted(best[w])[:3]:
        print(w, d, x0, y0, T)
