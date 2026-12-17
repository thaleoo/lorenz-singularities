#!/usr/bin/env python3
"""Independent decimal audit of saved certificates; does not re-execute Arb."""
import json, re, hashlib, argparse
from pathlib import Path
from decimal import Decimal as D, localcontext

def require(c,m):
    if not c: raise ArithmeticError(m)
def ball(s):
    m=re.fullmatch(r'\[([^ ]+) \+/- ([^ ]+)\]',s)
    if m:return D(m[1]),D(m[2])
    return D(s),D(0)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def audit(root):
    a=root/'aabb'; ab=root/'ab/hardened'; s=json.loads((a/'summary.json').read_text()); source=json.loads((root/'ab/source_manifest.json').read_text()); require(s['catalogue_sha256']==source['results/singularities_up_to_10_symbols.csv'],'catalogue hash mismatch'); require(len(s['checks'])==8 and all(v=='PASS' for v in s['checks'].values()),'execution incomplete')
    targets=[[D('2.9570245748252e-20'),D('-0.1645996972930292756601376151240357')],[D('3.507663161512076271723908851562'),D('-1.587414230462789881447863716562')],[D('29756.218917025072971371135633'),D('-422.903714720266492983515602')]]
    lim=[D('2e-34'),D('2e-30'),D('2e-24')]; boxes=[]; result={}
    for n in ('first','second'):
        d=a/n; c=json.loads((d/'f004_certificate.json').read_text()); require(c['status']=='PASS','certificate status'); w=json.loads((d/'word_certificate.json').read_text());require(w['word']=='AABB' and w['half_word']=='AA' and w['upward_crossing_steps_first_half']==[214,491],'word evidence');
        for f in ('validated.py','psi.py','psi_tail.py','f004_guard.py'):require(sha(d/f)==sha(ab/f),'shared code differs '+f)
        rr=[D(x) for x in c['halfwidths']]; vals=[[ball(x) for x in row] for row in c['centres']]; box=[[(mid-r-r0,mid+r+r0) for mid,r0 in row] for row,r in zip(vals,rr)];boxes.append(box)
        errors=[[max(abs(lo-v),abs(hi-v)) for (lo,hi),v in zip(row,t)] for row,t in zip(box,targets)]
        require(errors[0][0]<lim[0] and errors[0][1]<D('1e-34') and max(errors[1])<lim[1] and max(errors[2])<lim[2],'rounded table bound failed')
        dlo,dhi=box[2][1];err=max(abs(dlo+D('422.90371472026649298')),abs(dhi+D('422.90371472026649298')));require(dhi<0 and err<D('3.6e-18'),'Im D error bound failed')
        require(not box[0][1][0]<=D('-0.1636066901')<=box[0][1][1],'old distance not excluded for selected singularity')
        m,norm_rad=ball(c['scaled_complex_norm_upper']);require((m+norm_rad)*D(2).sqrt()<1,'contraction failed');
        log=(d/'match_proof.py.log').read_text();require('KRAWCZYK OK' in log,'missing matching log success');
        klines=re.findall(r'component (\d+) sup\|K-p~\| = (\[[^\]]+\])  r = (\[[^\]]+\]) OK',log);require(len(klines)==3,'inclusion logs incomplete')
        ratios=[]
        for i,ks,rs in klines:
            k,kr=ball(ks);r,rad=ball(rs);ratios.append((k+kr)/(r-rad))
        require(max(ratios)<D('0.011'),'inclusion ratio rounding failed')
        result[n]={'max_inclusion_ratio_upper':str(max(ratios)),'ImD_decimal_error_upper':str(err),'rounded_parameter_errors':[[str(x) for x in row] for row in errors],'scaled_complex_norm_upper':str(m+norm_rad)}
    for arow,brow in zip(*boxes):
        for (l,h),(l2,h2) in zip(arow,brow):require(max(l,l2)<=min(h,h2),'no overlap')
    return {'status':'PASS_SAVED_CERTIFICATE_AUDIT','shared_modules_identical':True,'catalogue_hash_matches':True,'overlap':True,'runs':result,'scope':'saved decimal enclosures and logs; not an independent interval execution'}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path,nargs='?',default=Path(__file__).parent);a=p.parse_args()
    with localcontext() as ctx:
        ctx.prec=190
        print(json.dumps(audit(a.root),indent=2))
