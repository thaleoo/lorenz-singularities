"""Builds the T06 files from the raw output of `lorenz-singularities full`.
Usage: python3 assemble.py <out_dir> <dest_dir> <old_singularities_csv>"""
import sys, csv, os, json, itertools
from decimal import Decimal, getcontext
getcontext().prec = 60
out, dest, oldcsv = sys.argv[1:4]
os.makedirs(dest, exist_ok=True)
sw = lambda w: w.translate(str.maketrans('AB', 'BA'))
canon = lambda w: min(w[i:] + w[:i] for i in range(len(w)))
def sym_type(w):
    m = canon(sw(w))
    return 'self-mirror' if m == w else 'mirror ' + m

orbits, sings, dups = [], [], []
for fn in sorted(os.listdir(out)):
    if not fn.endswith('.txt'): continue
    for line in open(os.path.join(out, fn)):
        f = line.strip().split(',')
        if f[0] == 'ORBIT': orbits.append(f[1:])
        elif f[0] == 'SING': sings.append(f[1:])
        elif f[0] in ('DUP', 'NOFIT'): dups.append(f)

# ---- orbit_catalog.csv
ocols = ['orbit_id', 'word', 'length', 'word_LR', 'symmetry', 'detected_word', 'bits',
         'x0', 'y0', 'z0', 'T', 'newton_residual', 'n_candidates', 'n_singularities']
nsing = {}
for s in sings: nsing[s[0]] = nsing.get(s[0], 0) + 1
orbits.sort(key=lambda o: (len(o[0]), o[0]))
oid = {}
with open(os.path.join(dest, 'orbit_catalog.csv'), 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(ocols)
    for i, (word, found, bits, x0, y0, T, res, ncand) in enumerate(orbits, 1):
        oid[word] = i
        w.writerow([i, word, len(word), word.replace('A', 'L').replace('B', 'R'), sym_type(word), found, bits,
                    x0, y0, '27', T, res, ncand, nsing.get(word, 0)])

# ---- table_s1.csv
scols = ['sing_id', 'orbit_id', 'word', 'k', 'bits', 'start_time', 'scan_radius', 'residue_sign',
         'Re_t0', 'Im_t0', 'Re_C', 'Im_C', 'Re_D', 'Im_D',
         'x_real', 'y_real', 'z_real',
         'fit1_log10_dist', 'fit1_log10_resid',
         'fit2_log10_dist', 'fit2_log10_resid', 'fit2_residue_sign',
         'fit2_Re_t0', 'fit2_Im_t0', 'fit2_Re_C', 'fit2_Im_C', 'fit2_Re_D', 'fit2_Im_D',
         'log10_reldiff_t0', 'log10_reldiff_C', 'log10_reldiff_D']
rows = []
for s in sings:
    (word, k, ts, r, sga, lt1, rna, t0r, t0i, cr, ci, dr, di, sgb, lt2, rnb,
     t0r2, t0i2, cr2, ci2, dr2, di2, et, ec, ed, xr, yr, zr) = s
    bits = next(o[2] for o in orbits if o[0] == word)
    rows.append([oid[word], word, int(k), bits, ts, r, sga, t0r, t0i, cr, ci, dr, di, xr, yr, zr,
                 lt1, rna, lt2, rnb, sgb, t0r2, t0i2, cr2, ci2, dr2, di2, et, ec, ed])
rows.sort(key=lambda r: (r[0], Decimal(r[7])))
with open(os.path.join(dest, 'table_s1.csv'), 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(scols)
    for j, r in enumerate(rows, 1): w.writerow([j] + r)
with open(os.path.join(dest, 'dedup_log.csv'), 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['kind', 'word', 'start_time', 'scan_radius'])
    for d in dups: w.writerow(d)

# ---- counts: enumeration of primitive words vs catalogue vs BDT
def primitive_words(n):
    for t in itertools.product('AB', repeat=n):
        w = ''.join(t)
        if 'A' in w and 'B' in w and canon(w) == w and all(w != w[:p] * (n // p) for p in range(1, n) if n % p == 0):
            yield w
bdt = {2: 1, 3: 1, 4: 2, 5: 3, 6: 5, 7: 9, 8: 16, 9: 28, 10: 51}
cat = {}
for o in orbits: cat[len(o[0])] = cat.get(len(o[0]), 0) + 1
with open(os.path.join(dest, 'counts_by_length.csv'), 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['length', 'words_no_exchange', 'classes_mod_exchange', 'self_mirror', 'catalogue_orbits', 'BDT_2015_table1', 'singularities', 'cum_words_no_exchange', 'cum_classes'])
    cw = cc = 0
    for n in range(2, 11):
        ws = list(primitive_words(n))
        cls = {min(x, canon(sw(x))) for x in ws}
        selfm = sum(1 for x in cls if canon(sw(x)) == x)
        cw += len(ws); cc += len(cls)
        ns = sum(1 for s in sings if len(s[0]) == n)
        w.writerow([n, len(ws), len(cls), selfm, cat.get(n, 0), bdt[n], ns, cw, cc])

# ---- check against the published survey file
old = {}
for r in csv.DictReader(open(oldcsv)):
    old.setdefault(r['word'], []).append(r)
issues = []
for word, lst in old.items():
    new = sorted([r for r in rows if r[1] == word], key=lambda r: Decimal(r[7]))
    lst = sorted(lst, key=lambda r: Decimal(r['Re_t0']))
    if len(new) != len(lst):
        issues.append(f'{word}: {len(lst)} rows published, {len(new)} now'); continue
    for a, b in zip(lst, new):
        for key, idx in [('T', None), ('Re_t0', 7), ('Im_t0', 8), ('Re_D', 11), ('Im_D', 12)]:
            va = Decimal(a[key]); vb = Decimal(b[idx]) if idx else Decimal(next(o[5] for o in orbits if o[0] == word))
            if abs(va - vb) > abs(va) * Decimal('1e-25') + Decimal('1e-25'):
                issues.append(f'{word} {key}: {va} vs {vb}')
summary = {'orbits': len(orbits), 'singularities': len(rows), 'dropped_candidates': len(dups),
           'max_newton_residual': max(float(o[6]) for o in orbits),
           'max_fit1_resid_log10': max(float(r[17]) for r in rows), 'max_fit2_resid_log10': max(float(r[19]) for r in rows),
           'max_log10_reldiff_D': max(float(r[29]) for r in rows), 'max_log10_reldiff_t0': max(float(r[27]) for r in rows),
           'min_Im_D': str(min(Decimal(r[12]) for r in rows)), 'max_Im_D': str(max(Decimal(r[12]) for r in rows)),
           'differences_vs_published_csv': issues[:50], 'n_differences': len(issues)}
json.dump(summary, open(os.path.join(dest, 'summary.json'), 'w'), indent=1)
print(json.dumps(summary, indent=1))
