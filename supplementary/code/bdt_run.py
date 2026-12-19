"""Run Newton (192 bits) from every BDT initial condition. Usage: bdt_run.py <ic_dir> <bin> <outfile>"""
import sys, os, re, subprocess, concurrent.futures as cf
icdir, binp, outf = sys.argv[1:4]
def parse(fn):
    path = os.path.join(icdir, fn)
    raw = open(path, 'rb').read()
    if raw[:2] == b'PK':  # one file in the archive is a Word document with a .txt name
        import zipfile, html
        x = zipfile.ZipFile(path).read('word/document.xml').decode('utf-8')
        x = re.sub(r'</w:p>', '\n', x)
        txt = html.unescape(re.sub(r'<[^>]+>', '', x))
    else:
        txt = raw.decode('latin-1')
    txt = txt.replace('\r\n', '\n').replace('\r', '\n')
    num = re.search(r'\*\s+(\d+)\s+(\d+)\s+(\d+)\s+([LR]+)\s*\n', txt)
    g = {k: re.search(r'^%s\s*=\s*([-0-9.eE+]+)' % k, txt, re.M | re.I).group(1) for k in 'TXY'}
    return fn, num.groups(), g
def run(item):
    fn, (n, m, k, symb), g = item
    p = subprocess.run([binp, 'full', '192', '1e-9', symb, g['X'][:25], g['Y'][:25], g['T'][:25]], capture_output=True, text=True)
    line = next((l for l in p.stdout.splitlines() if l.startswith('ORBIT')), 'ORBIT,NA')
    return '\t'.join([fn, n, m, k, symb, g['T'][:80], g['X'][:80], g['Y'][:80], line])
items = [parse(f) for f in sorted(os.listdir(icdir)) if f.endswith('.txt')]
with cf.ThreadPoolExecutor(4) as ex, open(outf, 'w') as fh:
    for r in ex.map(run, items): fh.write(r + '\n'); fh.flush()
