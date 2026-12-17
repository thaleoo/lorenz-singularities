"""Run original and hardened proof with provenance; no source repository is modified."""
from pathlib import Path
import argparse, hashlib, json, os, shutil, subprocess, sys, time
from f004_patch import patch_sources, alternate

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def manifest(root):
    return {str(p.relative_to(root)):sha(p) for p in sorted(root.rglob('*')) if p.is_file() and '.git' not in p.parts and not p.is_symlink()}
def run(p, cmd, log, expect_ok=True):
    with log.open('w') as f:
        proc=subprocess.run(cmd,cwd=p,stdout=f,stderr=subprocess.STDOUT,env={**os.environ,'PYTHONUNBUFFERED':'1','PYTHONOPTIMIZE':''})
    txt=log.read_text(errors='replace')
    if expect_ok and (proc.returncode or 'FAILED' in txt or ' NO\n' in txt):
        raise RuntimeError(f'Failure in {log}: exit={proc.returncode}')
    return proc.returncode,txt

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('repo',type=Path); ap.add_argument('out',type=Path); args=ap.parse_args()
    repo=args.repo.resolve(); out=args.out.resolve()
    if out == repo or repo in out.parents: raise ValueError("output must be outside the source repository")
    out.mkdir(parents=True,exist_ok=False)
    status={'status':'INCOMPLETE','source':str(repo),'started':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'checks':{}}
    def save(): (out/'summary.json').write_text(json.dumps(status,indent=2)+'\n')
    save()
    try:
        import flint
        status['python']=sys.version; status['python_flint']=flint.__version__
        if flint.__version__!='0.9.0': raise RuntimeError('Expected python-flint 0.9.0 (original version)')
        proof=repo/'proof'; assert proof.is_dir()
        result=subprocess.run(['git','-C',str(repo),'rev-parse','HEAD'],capture_output=True,text=True)
        status['commit']=result.stdout.strip() if result.returncode==0 else None
        status['source_kind']='git checkout' if status['commit'] else 'extracted archive (verify Zenodo provenance separately)'
        (out/'source_manifest.json').write_text(json.dumps(manifest(repo),indent=2))
        for variant in ['original','hardened','alternate']:
            dst=out/variant; shutil.copytree(proof,dst,ignore=shutil.ignore_patterns('*.pkl','*.log','__pycache__','f004_certificate.json'))
            if variant!='original': patch_sources(dst)
            if variant=='alternate': alternate(dst)
            for file,argv in [('orbit_proof.py',[]),('cont_proof.py',[]),('match_proof.py',['100'])]:
                code,txt=run(dst,[sys.executable,file,*argv],dst/(file+'.log'))
                if file!='cont_proof.py' and txt.count('KRAWCZYK OK')!=1: raise RuntimeError('missing unique success marker '+variant+'/'+file)
                if file=='orbit_proof.py' and not (dst/'orbit_box.pkl').is_file(): raise RuntimeError('missing orbit box')
                if file=='cont_proof.py' and not (dst/'xstar.pkl').is_file(): raise RuntimeError('missing continued state')
            status['checks'][variant]='PASS'; save()
        # A negative control in a fresh copy. A factor below one should fail matching inclusion.
        dst=out/'negative'; shutil.copytree(out/'hardened',dst,ignore=shutil.ignore_patterns('*.log','f004_certificate.json','__pycache__'))
        rc,txt=run(dst,[sys.executable,'match_proof.py','0.001'],dst/'negative.log',expect_ok=False)
        if rc==0 or 'matching Krawczyk inclusion/contraction failed' not in txt or (dst/'f004_certificate.json').exists(): raise RuntimeError('negative control did not fail as intended; inspect log')
        status['checks']['negative_matching']='PASS'
        # Independent negative test for overlap-safe max.
        rc,_=run(out/'hardened',[sys.executable,'-c',"from flint import arb; from f004_guard import upper_max; a=arb(1,1); b=arb(2,2); assert upper_max(a,b)>=a.upper() and upper_max(a,b)>=b.upper(); print('PASS')"],out/'max_test.log')
        status['checks']['upper_max']='PASS'
        # Compare the parameter boxes; overlap is diagnostic, not proof of branch identity.
        from flint import arb, ctx
        ctx.prec=400
        certs=[json.loads((out/x/'f004_certificate.json').read_text()) for x in ['hardened','alternate']]
        boxes=[[[arb(z)+arb(0,arb(r)) for z in c] for c,r in zip(cert['centres'],cert['halfwidths'])] for cert in certs]
        status['matching_boxes_overlap']=[all(x.overlaps(y) for x,y in zip(a,b)) for a,b in zip(*boxes)]
        if not all(status['matching_boxes_overlap']): raise RuntimeError('two matching boxes do not overlap')
        status['checks']['overlap_diagnostic']='PASS'
        status['status']='PASS_EXECUTION_NOT_FORMAL_CODE_REVIEW'; save()
    except Exception as exc:
        status['status']='FAIL_OR_BLOCKED';status['error']=repr(exc);save();raise
    finally:
        (out/'output_manifest.json').write_text(json.dumps(manifest(out),indent=2))
if __name__=='__main__': main()
