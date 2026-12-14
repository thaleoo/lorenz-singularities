"""Independent check of Im t0 from the decay of the Fourier coefficients of x(t).
Usage: python3 fourier.py <BIN> <x0> <y0> <T> [N] [bits]
For a periodic orbit analytic in the strip |Im t| < delta, the Fourier
coefficients satisfy |c_k| ~ exp(-2 pi k delta / T). We fit the slope of
log|c_k| over a window of k and print delta for several windows."""
import sys, subprocess, numpy as np
binp, x0, y0, T = sys.argv[1:5]
N = int(sys.argv[5]) if len(sys.argv) > 5 else 4096
bits = sys.argv[6] if len(sys.argv) > 6 else '128'
out = subprocess.run([binp, 'sample', bits, x0, y0, T, str(N)], capture_output=True, text=True).stdout.split()
Tp = float(out[0]); x = np.array([float(v) for v in out[1:]])
c = np.abs(np.fft.rfft(x)) / N
k = np.arange(len(c))
print('T =', Tp, ' N =', N)
for lo, hi in [(20, 60), (40, 100), (60, 140), (80, 180)]:
    sel = (k >= lo) & (k <= hi) & (c > 1e-14 * c.max())
    if sel.sum() < 5: continue
    s = np.polyfit(k[sel], np.log(c[sel]), 1)[0]
    print('k in [%d, %d] (%d modes above round-off): delta = %.5f' % (lo, hi, sel.sum(), -s * Tp / (2 * np.pi)))
