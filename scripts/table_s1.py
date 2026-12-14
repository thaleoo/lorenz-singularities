"""Table S1: the 957 singularities, as CSV (20 digits) and as a LaTeX longtable (12 digits).
Usage: python3 table_s1.py results/singularities_up_to_10_symbols.csv out_dir
Convention of the CSV: Im t0 > 0 (eta = log(i (t - t0))). The values of
Viswanath and Sahutoglu's convention (Im t0 < 0) are the complex conjugates."""
import sys, os
from decimal import Decimal, getcontext
getcontext().prec = 40
csv, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
lines = list(open(csv))
hdr = lines[0].strip().split(',')
rows = [l.strip().split(',') for l in lines[1:] if l.count(',') >= 15]
idx = {h: i for i, h in enumerate(hdr)}
cols = ['T', 'Re_t0', 'Im_t0', 'Re_C', 'Im_C', 'Re_D', 'Im_D']
rows.sort(key=lambda r: (len(r[0]), r[0], Decimal(r[idx['Re_t0']])))
def sig(s, n):
    return '{:.{}g}'.format(Decimal(s), n)
with open(os.path.join(out, 'table_s1.csv'), 'w') as f:
    f.write('word,' + ','.join(cols) + '\n')
    for r in rows:
        f.write(r[0] + ',' + ','.join(sig(r[idx[c]], 20) for c in cols) + '\n')
def fx(s, d):
    return ('{:.%df}' % d).format(Decimal(s))
with open(os.path.join(out, 'table_s1_rows.tex'), 'w') as f:
    for r in rows:
        f.write('%s & %s & %s & %s & %s & %s & %s \\\\\n' % (
            r[0], fx(r[idx['Re_t0']], 10), fx(r[idx['Im_t0']], 12),
            fx(r[idx['Re_C']], 10), fx(r[idx['Im_C']], 10),
            fx(r[idx['Re_D']], 6), fx(r[idx['Im_D']], 6)))
print(len(rows), 'rows written')
