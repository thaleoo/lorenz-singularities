#!/usr/bin/env python3
"""Recompute proofs and grouped CV in a fresh output directory. Do not alter archive."""
import argparse, hashlib, json, os, shutil, subprocess, sys, csv, math
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def require(c,m):
    if not c: raise RuntimeError(m)
def run(script,args,cwd,log,negative=False):
    with log.open('w') as f:
        r=subprocess.run([sys.executable,'-B',str(script),*args],cwd=cwd,stdout=f,stderr=subprocess.STDOUT,env={**os.environ,'PYTHONOPTIMIZE':'','PYTHONUNBUFFERED':'1'})
    t=log.read_text()
    if negative: require(r.returncode!=0 and 'matching Krawczyk inclusion/contraction failed' in t,'negative control failed')
    else: require(r.returncode==0,f'{script} failed; see {log}')
    return t

def manifest(root):
    return {p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in root.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='SHA256.json'}
def verify_archive():
    require(manifest(ROOT)==json.loads((ROOT/'SHA256.json').read_text()),'archive manifest mismatch')
    require(manifest(ROOT/'upstream')==json.loads((ROOT/'UPSTREAM_SHA256.json').read_text()),'upstream manifest mismatch')
def compare_cv(old,new):
    def rows(path):
        with path.open(newline='') as f: return list(csv.DictReader(f))
    require(rows(old/'folds.csv')==rows(new/'folds.csv'),'frozen partitions differ')
    a,b=rows(old/'cv_metrics.csv'),rows(new/'cv_metrics.csv');require(len(a)==len(b)==112,'wrong model count')
    results=[]
    for x,y in zip(a,b):
        for k in ('model','target','degree','n_coeff'): require(x[k]==y[k],'model identity mismatch')
        d={k:x[k] for k in ('model','target','degree','n_coeff')}
        for k in ('RMSE','MAE','max_abs_error','group_equal_RMSE','group_equal_MAE'):
            u,v=float(x[k]),float(y[k]);require(math.isfinite(u) and math.isfinite(v),'nonfinite metric');d[k+'_archived']=u;d[k+'_replayed']=v;d[k+'_abs_difference']=abs(v-u)
        d['rank_archived']=int(x['min_rank']);d['rank_replayed']=int(y['min_rank']);d['condition_archived']=float(x['max_condition']);d['condition_replayed']=float(y['max_condition']);results.append(d)
    return results

def main():
    p=argparse.ArgumentParser();p.add_argument('out',type=Path);p.add_argument('--catalogue-only',action='store_true');a=p.parse_args();out=a.out.resolve();require(not out.is_relative_to(ROOT),'output must be outside archive');verify_archive();out.mkdir(parents=True,exist_ok=False)
    rep=ROOT/'reproduction';status={}
    if not a.catalogue_only:
        import flint
        require(flint.__version__=='0.9.0','expected python-flint 0.9.0')
        for label,src,word in [('ab_first',rep/'ab/hardened',False),('ab_second',rep/'ab/alternate',False),('aabb_first',rep/'aabb/first',True),('aabb_second',rep/'aabb/second',True)]:
            dest=out/label;dest.mkdir()
            for f in src.glob('*.py'):shutil.copy2(f,dest/f.name)
            for s in ['orbit_proof.py']+(['word_proof.py'] if word else [])+['cont_proof.py','match_proof.py']:
                text=run(dest/s,[],dest,dest/(s+'.log'))
                if s in ['orbit_proof.py','match_proof.py']:require('KRAWCZYK OK' in text,'missing successful inclusion')
            cert=json.loads((dest/'f004_certificate.json').read_text());require(cert['status']=='PASS','certificate failed')
            if word:require(json.loads((dest/'word_certificate.json').read_text())['word']=='AABB','symbolic word mismatch')
            status[label]='PASS'
        dest=out/'ab_first';(dest/'f004_certificate.json').rename(dest/'accepted_certificate.json')
        run(dest/'match_proof.py',['0.001'],dest,dest/'negative.log',True);require(not (dest/'f004_certificate.json').exists(),'negative run saved certificate');status['negative']='PASS';run(ROOT/'verify_certificates.py',[str(out)],out,out/'certificate_audit.json');status['saved_enclosure_audit']='PASS'
    cat=ROOT/'upstream/results/singularities_up_to_10_symbols.csv';expected=json.loads((rep/'catalogue/catalog_summary.json').read_text());require(hashlib.sha256(cat.read_bytes()).hexdigest()==expected['source_sha256'],'catalogue hash mismatch')
    run(rep/'f005_catalog_cv.py',[str(cat),str(out/'catalogue'),'--folds',str(rep/'catalogue/folds.csv')],out,out/'catalogue.log');actual=json.loads((out/'catalogue/catalog_summary.json').read_text());require(actual==expected,'catalogue summary mismatch');status['catalogue']='PASS';status['cv']='RECOMPUTED_FROZEN_FOLDS_COMPARE_FLOATING_POINT_METRICS'; comparison=compare_cv(rep/'catalogue',out/'catalogue');(out/'cv_comparison.json').write_text(json.dumps(comparison,indent=2)+'\n') 
    (out/'replay_status.json').write_text(json.dumps(status,indent=2)+'\n');print(json.dumps(status,indent=2))
if __name__=='__main__':main()
