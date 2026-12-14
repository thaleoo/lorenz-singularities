"""Better starting point for an orbit whose guesses from guesses10.py failed.
Usage (from the work directory): python3 refine.py <word> >> guesses10.txt

Newton in double precision on the return map to z = 27, with RK4 and a
backtracking line search. Prints one line in the format of guesses10.txt
if the orbit converges and has the right symbol sequence."""
import sys
import numpy as np

H = 5e-4  # RK4 step


def lorenz(s):
    x, y, z = s
    return np.array([10*(y-x), 28*x-y-x*z, -8/3*z+x*y])


def rk4_step(s):
    k1 = lorenz(s)
    k2 = lorenz(s+H/2*k1)
    k3 = lorenz(s+H/2*k2)
    k4 = lorenz(s+H*k3)
    return s+H/6*(k1+2*k2+2*k3+k4)


def upward_crossings(x, y):
    """Yield (state before, state after, time before) at each upward crossing of z = 27."""
    s = np.array([x, y, 27.0])
    t = 0
    while True:
        ns = rk4_step(s)
        if t > 0.05 and s[2] < 27 <= ns[2]:
            yield s, ns, t
        s = ns
        t += H


def kth_return(x, y, k):
    """(x, y, t) at the k-th upward crossing of z = 27, by linear interpolation."""
    for n, (s, ns, t) in enumerate(upward_crossings(x, y), 1):
        if n == k:
            a = (27-s[2])/(ns[2]-s[2])
            p = s+a*(ns-s)
            return p[0], p[1], t+a*H


def symbols(x, y, k):
    """The first k symbols (A: x < 0, B: x > 0)."""
    w = ''
    for s, _, _ in upward_crossings(x, y):
        w += 'A' if s[0] < 0 else 'B'
        if len(w) == k:
            return w


def least_rotation(w):
    return min(w[i:]+w[:i] for i in range(len(w)))


def newton(x, y, k):
    """Newton on (x, y) -> k-th return - (x, y). Returns (x, y, T, converged)."""
    for _ in range(30):
        X, Y, T = kth_return(x, y, k)
        F = np.array([X-x, Y-y])
        if np.abs(F).max() < 1e-10:
            return x, y, T, True
        e = 1e-7
        J = np.zeros((2, 2))
        for j, (dx, dy) in enumerate([(e, 0), (0, e)]):
            X2, Y2, _ = kth_return(x+dx, y+dy, k)
            J[:, j] = (np.array([X2-x-dx, Y2-y-dy])-F)/e
        step = np.linalg.solve(J, -F)
        lam = 1.0
        while lam > 1e-3:
            X2, Y2, _ = kth_return(x+lam*step[0], y+lam*step[1], k)
            if np.abs([X2-x-lam*step[0], Y2-y-lam*step[1]]).max() < np.abs(F).max():
                break
            lam /= 2
        x, y = x+lam*step[0], y+lam*step[1]
    return x, y, T, False


word = sys.argv[1]
k = len(word)
for line in open('guesses10.txt'):
    w, _, x, y, _ = line.split()
    if w != word:
        continue
    x, y, T, ok = newton(float(x), float(y), k)
    if ok and least_rotation(symbols(x, y, k)) == word:
        # float() so that numpy 2 prints plain numbers, not np.float64(...)
        print(word, 0, repr(float(x)), repr(float(y)), repr(float(T)))
        break
