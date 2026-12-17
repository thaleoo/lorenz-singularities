#!/usr/bin/env python3
"""Read saved decimal enclosures; check sign, decimal errors and overlap (not Arb)."""
import json,re,sys
from pathlib import Path
from decimal import Decimal as D,localcontext
ROOT=Path(__file__).resolve().parent

def require(c,m):
    if not c: raise ArithmeticError(m)
def ball(s):
    a=re.fullmatch(r'\[([^ ]+) \+/- ([^ ]+)\]',s)
    return (D(a[1]),D(a[2])) if a else (D(s),D(0))
def box(c):
    return [[(m-r-e,m+r+e) for m,e in map(ball,cs)] for cs,r in zip(c['centres'],map(D,c['halfwidths']))]
def audit(paths):
    out={}; boxes={}
    with localcontext() as ctx:
        ctx.prec=200
        for label,p in paths.items():
            cert=json.loads(p.read_text());require(cert['status']=='PASS','certificate status '+label)
            b=box(cert);boxes[label]=b
            t=D('-472.3884138724854433') if label.startswith('ab_') else D('-422.90371472026649298')
            lim=D('4e-17') if label.startswith('ab_') else D('3.6e-18')
            lo,hi=b[2][1];err=max(abs(lo-t),abs(hi-t));require(hi<0 and err<lim,'ImD bound '+label)
            m,e=ball(cert['scaled_complex_norm_upper']);require((m+e)*D(2).sqrt()<1,'contraction '+label)
            if label.startswith('aabb_'):
                require(max(abs(x+D('0.1645996972930292756601376151240357')) for x in b[0][1])<D('1e-34'),'AABB distance')
                require(json.loads((p.parent/'word_certificate.json').read_text())['word']=='AABB','AABB word')
            out[label]={'ImD_error_upper':str(err),'scaled_complex_norm_upper':str(m+e),'status':'PASS_SAVED_ENCLOSURE'}
        for prefix in ('ab','aabb'):
            a,b=boxes[prefix+'_first'],boxes[prefix+'_second']
            require(all(max(l,k)<=min(h,j) for ar,br in zip(a,b) for (l,h),(k,j) in zip(ar,br)),'nonoverlap '+prefix)
    return out
if __name__=='__main__':
    base=Path(sys.argv[1]) if len(sys.argv)>1 else None
    if base:
        paths={k:base/k/('accepted_certificate.json' if k=='ab_first' else 'f004_certificate.json') for k in ('ab_first','ab_second','aabb_first','aabb_second')}
    else:
        paths={k:ROOT/'reproduction'/d/'f004_certificate.json' for k,d in [('ab_first','ab/hardened'),('ab_second','ab/alternate'),('aabb_first','aabb/first'),('aabb_second','aabb/second')]}
    print(json.dumps(audit(paths),indent=2))
