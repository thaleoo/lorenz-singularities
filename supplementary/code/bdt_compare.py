"""Builds bdt_comparison.csv. Usage: bdt_compare.py <bdt_newton.tsv> <orbit_catalog.csv> <out.csv>"""
import sys, csv
from decimal import Decimal, getcontext
getcontext().prec = 100
tsv, catf, outf = sys.argv[1:4]
sw = lambda w: w.translate(str.maketrans('AB', 'BA'))
canon = lambda w: min(w[i:] + w[:i] for i in range(len(w)))
cls = lambda w: min(canon(w), canon(sw(w)))
cat = {r['word']: r for r in csv.DictReader(open(catf))}
catcls = {cls(w): r for w, r in cat.items()}
rows, used, issues = [], set(), []
def mag(x): return f'{x:.1e}' if x else '0'
for line in open(tsv):
    fn, num, mult, k, symb, Tb, Xb, Yb, orb = line.rstrip('\n').split('\t')
    o = orb.split(',')
    wab = symb.replace('L', 'A').replace('R', 'B')
    c = cls(wab)
    ours = catcls.get(c)
    det = o[2]
    Tn, xn, yn, res = Decimal(o[6]), Decimal(o[4]), Decimal(o[5]), o[7]
    dT_newton = abs(Tn - Decimal(Tb)); dx = abs(xn - Decimal(Xb)); dy = abs(yn - Decimal(Yb))
    dT_cat = abs(Decimal(ours['T']) - Decimal(Tb)) if ours else None
    word_ok = ours is not None and cls(det) == c
    if ours: used.add(ours['word'])
    flag = 'ok'
    if not word_ok: flag = 'word mismatch'
    elif max(dT_newton, dx, dy, dT_cat) > Decimal('1e-35'): flag = 'value mismatch'
    if flag != 'ok': issues.append((fn, flag))
    rows.append([num, mult, k, symb, fn, wab, det, ours['orbit_id'] if ours else '', ours['word'] if ours else '',
                 'mirror' if ours and canon(wab) != ours['word'] else 'same',
                 Tb[:45], Xb[:45], Yb[:45], o[6], o[4], o[5], res,
                 mag(dT_newton), mag(dx), mag(dy), mag(dT_cat) if dT_cat is not None else '', flag])
rows.sort(key=lambda r: int(r[0]))
with open(outf, 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['bdt_num', 'bdt_mult', 'bdt_num_same_mult', 'bdt_symb', 'bdt_file', 'bdt_word_AB', 'word_detected_from_bdt_point',
                'orbit_id', 'catalogue_word', 'bdt_vs_catalogue_representative',
                'bdt_T_45', 'bdt_x_45', 'bdt_y_45', 'newton_T', 'newton_x', 'newton_y', 'newton_residual',
                'absdiff_T_newton', 'absdiff_x', 'absdiff_y', 'absdiff_T_catalogue', 'status'])
    w.writerows(rows)
print(len(rows), 'rows; catalogue orbits matched:', len(used), 'of', len(cat))
print('missing from BDT:', sorted(set(cat) - used))
print('issues:', issues)
import collections
print(collections.Counter(r[9] for r in rows))
print('max diffs', max(Decimal(r[17]) for r in rows), max(Decimal(r[18]) for r in rows), max(Decimal(r[19]) for r in rows), max(Decimal(r[20]) for r in rows))
