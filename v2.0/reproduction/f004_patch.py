"""Fail-closed, narrow patch of the publicly inspected AB proof, on a COPY only."""
from pathlib import Path
import ast
import re
import sys

HELPER = '''from flint import arb

def upper_max(*values):
    """Maximize outward upper endpoints, never overlapping balls themselves."""
    vals = list(values[0]) if len(values) == 1 else list(values)
    if not vals:
        raise ValueError("empty maximum")
    ends = [arb(v).upper() for v in vals]
    if not all(x.is_finite() and x.is_exact() for x in ends):
        raise ArithmeticError("nonfinite or nonexact upper endpoint")
    return max(ends)

def require(condition, message):
    if not condition:
        raise ArithmeticError(message)
'''

def once(s, old, new):
    if s.count(old) != 1:
        raise ValueError(f'Expected exactly one anchor: {old!r}; found {s.count(old)}. Inspect source revision.')
    return s.replace(old, new, 1)

def patch_sources(root):
    root=Path(root)
    for name in ['validated.py','psi_tail.py','orbit_proof.py','match_proof.py','cont_proof.py','psi.py']:
        if not (root/name).is_file(): raise FileNotFoundError(root/name)
    if (root/'f004_guard.py').exists(): raise RuntimeError('Patch already exists; use fresh copy.')
    (root/'f004_guard.py').write_text(HELPER)
    for name in ['validated.py','psi_tail.py','orbit_proof.py','match_proof.py']:
        p=root/name; s=p.read_text(); tree=ast.parse(s)
        lines=s.splitlines(keepends=True)
        # Only replace direct max(...) calls involving bounds; leave the argmax over (endpoint,index) intact.
        for node in sorted((n for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id=='max'), key=lambda n:(n.lineno,n.col_offset), reverse=True):
            text=ast.get_source_segment(s,node)
            if 'y0[j]/K2**j' in text: continue
            i=node.func.lineno-1; j=node.func.col_offset
            if lines[i][j:j+3]!='max': raise RuntimeError('Unexpected max location')
            lines[i]=lines[i][:j]+'upper_max'+lines[i][j+3:]
        s=''.join(lines)
        # Insert after flint import (module docstrings remain intact).
        match=re.search(r'^from flint import [^\n]+\n',s,re.M)
        if not match: raise RuntimeError('missing import')
        s=s[:match.end()]+'from f004_guard import upper_max, require\n'+s[match.end():]
        if name=='orbit_proof.py':
            s=once(s,"print('KRAWCZYK OK' if ok and normM < 1 else 'FAILED')",'''require(ok and arb(2).sqrt()*normM < 1, "orbit Krawczyk inclusion/contraction failed")
require(all(c.real.is_exact() and c.imag.is_zero() for c in v), "orbit centre not exactly real")
require(v[2].real-r > 0, "period not positive")
# Transversality, and separation from equilibria at the certified phase.
x,y = [c+rb for c in v[:2]]
require((x*y-acb(72)).real < 0, "section not certified downward transverse")
print('KRAWCZYK OK')''')
        elif name=='match_proof.py':
            s=once(s,'u = (-I*tau).log() + C\n    L =', 'require((-I*tau).real > 0, "tail domain not certified inside right half-plane")\n    u = (-I*tau).log() + C\n    L =')
            s=once(s,'    J, ts = J_box(p, r, rho)', '''    require(all(x > 0 and x.is_exact() for x in r), "invalid matching radii")
    require(all(c.real.is_exact() and c.imag.is_exact() for c in p), "matching centre not exact")
    J, ts = J_box(p, r, rho)''')
            s=once(s,'    ok = ok and nrm < 1\n    print(\'KRAWCZYK OK\' if ok else \'FAILED\')', '''    require(ok and arb(2).sqrt()*nrm < 1, "matching Krawczyk inclusion/contraction failed")
    d_im = p[2].imag + arb(0,r[2])
    require(d_im < 0, "Im D not rigorously negative")
    # Compare against the exact decimal printed in the manuscript, not only against zero.
    target = arb('-472.3884138724854433')
    if N == 60:
        require(abs(d_im-target).upper() < arb('4e-17'), "published Im D error bound not recovered")
    import json
    with open('f004_certificate.json','w') as fh:
        json.dump({'centres': [[c.real.str(140),c.imag.str(140)] for c in p],
                   'halfwidths': [x.str(140) for x in r],
                   'ImD': d_im.str(140), 'scaled_complex_norm_upper': nrm.str(140),
                   'published_ImD_error_upper': abs(d_im-target).upper().str(140),
                   'N': N, 'M': M, 'tstar': tstar.str(140), 'status':'PASS'},fh,indent=2)
    print('KRAWCZYK OK')''')
        ast.parse(s); p.write_text(s)
    # Main continuation is unchanged apart from executable guards in vstep.
    return root

def alternate(root):
    root=Path(root)
    for name in ['cont_proof.py','match_proof.py']:
        p=root/name; s=p.read_text(); s=once(s,"arb('-0.1614501')", "arb('-0.1624501')")
        if name=='match_proof.py': s=once(s,'N = 60 ', 'N = 70 ')
        ast.parse(s); p.write_text(s)

if __name__=='__main__':
    patch_sources(sys.argv[1])
