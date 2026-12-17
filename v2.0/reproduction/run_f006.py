#!/usr/bin/env python3
"""F006: attempt a validated AABB half-return, symbolic word and two psi matches.
Run with the F004 virtualenv; makes new copies, never modifies F004 or GitHub.
A pass proves existence of the selected singularity, not nearest-singularity status.
"""
import argparse,csv,hashlib,json,os,shutil,subprocess,sys,zipfile
from pathlib import Path
from decimal import Decimal
COMMIT='724c98dc72b531e099ac853fd335910c32095965'
CAT_SHA='762837ed3311bd48cad1e08ed77669093ef9d22df9631aac72216971418f3543'

def sub(s,a,b):
    if a not in s: raise RuntimeError('Missing expected anchor: '+a)
    return s.replace(a,b)

def prepare(src,dst,row,alt=False):
    dst.mkdir(parents=True)
    for name in ('validated.py','psi.py','psi_tail.py','f004_guard.py','orbit_proof.py','cont_proof.py','match_proof.py'):
        shutil.copy2(src/name,dst/name)
    p=dst/'orbit_proof.py';s=p.read_text()
    s=sub(s,'NST = 512','NST = 512')
    s=sub(s,'ctx.prec = 400','ctx.prec = 480')
    s=sub(s,'P = 70','P = 80')
    z=row['z_at_Re_t0']; x=row['x_at_Re_t0']; y=row['y_at_Re_t0']; T=str(Decimal(row['T'])/2)
    s=sub(s,'def mid(a):',f"Z0 = acb(arb({z!r}).mid())\n\ndef mid(a):")
    s=sub(s,'acb(27)','Z0')
    s=sub(s,'[S[0]-x0, S[1]-y0, S[2]-27]','[S[0]+x0, S[1]+y0, S[2]-Z0]')
    s=sub(s,'Vs[0][0]-1','Vs[0][0]+1');s=sub(s,'Vs[1][1]-1','Vs[1][1]+1')
    i=s.index('v = [acb(');j=s.index('\n\n# 1)',i)
    s=s[:i]+f'v = [acb({x!r}), acb({y!r}), acb({T!r})]'+s[j:]
    s=sub(s,'range(2):','range(3):')
    s=sub(s,'(x*y-acb(72)).real < 0','(x*y-8*Z0/3).real > 0')
    s=sub(s,'section not certified downward transverse','section not certified upward transverse')
    s=sub(s,"'T  ='","'half period H ='" )
    s=sub(s,"'r_exp': 120}","'r_exp': 120, 'z0': Z0.real.str(160, radius=False)}")
    p.write_text(s)
    p=dst/'cont_proof.py';s=p.read_text();s=sub(s,'ctx.prec = 400','ctx.prec = 480');s=sub(s,'P = 70','P = 80')
    s=sub(s,'acb(27)',"acb(arb(d['z0'])+arb(0,arb(2)**-300))")
    b='-0.1555997' if alt else '-0.1545997'
    s=sub(s,"arb('0.5857551'), arb('-0.1614501')",f"arb(0), arb({b!r})")
    s=sub(s,'    t = a\n    n = 0','    if a == b: return S, 0\n    t = a\n    n = 0');p.write_text(s)
    p=dst/'match_proof.py';s=p.read_text();s=sub(s,'ctx.prec = 400','ctx.prec = 480')
    s=sub(s,"arb('0.5857551'), arb('-0.1614501')",f"arb(0), arb({b!r})")
    if alt:s=sub(s,'N = 60','N = 70')
    i=s.index('    p = [acb(');j=s.index('\n    # Newton refinement',i)
    s=s[:i]+f"    p = [acb('0', {str(-Decimal(row['Im_t0']))!r}), acb({row['Re_C']!r}, {str(-Decimal(row['Im_C']))!r}), acb({row['Re_D']!r}, {str(-Decimal(row['Im_D']))!r})]"+s[j:]
    s=sub(s,"target = arb('-472.3884138724854433')\n    if N == 60:\n        require(abs(d_im-target).upper() < arb('4e-17'), \"published Im D error bound not recovered\")",'''target = arb('-422.90371472026649298')
    delta = -p[0].imag + arb(0,r[0])
    require(delta > arb('0.1645996972929') and delta < arb('0.1645996972932'), "AABB distance not enclosed near expected value")
    require(not delta.contains(arb('0.1636066901')), "old distance not excluded for this selected singularity")''')
    s=sub(s,"'N': N, 'M': M,", "'distance': delta.str(140), 'N': N, 'M': M,")
    p.write_text(s)
    # Confirm syntactic validity without executing Arb in the preparation phase.
    for f in dst.glob('*.py'):compile(f.read_text(),str(f),'exec')

WORD=r'''"""Validate the symbolic word on the half-period orbit enclosure, using all time segments."""
import pickle,json
from flint import arb,acb,ctx
from validated import vstep
from f004_guard import require
ctx.prec=480
p=pickle.load(open('orbit_box.pkl','rb'))
r=arb(2)**-p['r_exp']+arb(2)**-300
# The exact dyadic z0 centre is enclosed by the serialized decimal.
S=[acb(arb(p['v'][0])+arb(0,r)),acb(arb(p['v'][1])+arb(0,r)),acb(arb(p['z0'])+arb(0,arb(2)**-300))]
H=arb(p['v'][2])+arb(0,r);require(H>0,'nonpositive half-period')
N=512;h=H/N; hu=arb(h.upper()); hb=acb(hu/2+arb(0,hu/2))
def side(a):
    require(a>0 or a<0,'endpoint too close to section')
    return 1 if a>0 else -1
word=[];cross=[]
for j in range(N):
    q=vstep(S,hb,80); nxt=vstep(S,acb(h),80)
    a,b=side(S[2].real-27),side(nxt[2].real-27)
    if (q[2].real-27).contains(0):
        fz=(q[0]*q[1]-8*q[2]/3).real
        require(fz>0 or fz<0,'section crossing not certified transverse: '+str(j))
        if a!=b:
            require((fz>0 and a<b) or (fz<0 and a>b),'direction contradiction')
            if a<b:
                x=q[0].real; require(x>0 or x<0,'symbol sign uncertain')
                word.append('B' if x>0 else 'A');cross.append(j)
    else:require(a==b,'missed section crossing')
    S=nxt
half=''.join(word);full=half+half.translate(str.maketrans('AB','BA'))
require(len(full)==4 and min(full[i:]+full[:i] for i in range(4))=='AABB','unexpected word: '+full)
print('CERTIFIED WORD',full,'half upward crossing step indices',cross)
json.dump({'half_word':half,'word':full,'upward_crossing_steps_first_half':cross,'steps':N,'status':'PASS'},open('word_certificate.json','w'),indent=2)
'''

def main():
    p=argparse.ArgumentParser();p.add_argument('run',type=Path,help='F004 run directory');p.add_argument('out',type=Path);p.add_argument('--prepare-only',action='store_true');a=p.parse_args()
    root=a.run.resolve(); out=a.out.resolve(); src=root/'proof_audit/hardened'; cat=root/'source/github/results/singularities_up_to_10_symbols.csv'
    if not a.prepare_only:
        import flint
        if flint.__version__ != '0.9.0': raise RuntimeError('python-flint 0.9.0 required')
    assert hashlib.sha256(cat.read_bytes()).hexdigest()==CAT_SHA, 'catalogue hash mismatch'
    manifest=json.loads((root/'proof_audit/output_manifest.json').read_text())
    for name in ('validated.py','psi.py','psi_tail.py','f004_guard.py','orbit_proof.py','cont_proof.py','match_proof.py'):
        if hashlib.sha256((src/name).read_bytes()).hexdigest()!=manifest['hardened/'+name]: raise RuntimeError('hardened source hash mismatch '+name)
    commit=subprocess.check_output(['git','-C',str(root/'source/github'),'rev-parse','HEAD'],text=True).strip();assert commit==COMMIT,'commit mismatch'
    rows=[r for r in csv.DictReader(cat.open()) if r['word']=='AABB' and Decimal(r['x_at_Re_t0'])>0]
    row=min(rows,key=lambda r:Decimal(r['Im_t0']));out.mkdir(parents=True,exist_ok=False)
    (out/'seed.json').write_text(json.dumps(row,indent=2));summary={'commit':commit,'catalogue_sha256':CAT_SHA,'checks':{},'scope':'selected singularity, not nearest-singularity exclusion'}
    def save(): (out/'summary.json').write_text(json.dumps(summary,indent=2))
    save()
    try:
        for name,alt in [('first',False),('second',True)]:
            dst=out/name;prepare(src,dst,row,alt);(dst/'word_proof.py').write_text(WORD);compile(WORD,'word_proof.py','exec')
            if a.prepare_only:continue
            for file in ('orbit_proof.py','word_proof.py','cont_proof.py','match_proof.py'):
                print(name,file,flush=True)
                with (dst/(file+'.log')).open('w') as log:
                    rc=subprocess.run([sys.executable,file],cwd=dst,stdout=log,stderr=subprocess.STDOUT,env={**os.environ,'PYTHONOPTIMIZE':'','PYTHONUNBUFFERED':'1'}).returncode
                if rc:raise RuntimeError(f'{name}/{file} failed, exit {rc}; see log')
                summary['checks'][name+'/'+file]='PASS';save()
        if a.prepare_only:summary['status']='PREPARED_ONLY'
        else:
            from flint import arb,ctx
            ctx.prec=480
            c=[json.loads((out/n/'f004_certificate.json').read_text()) for n in ('first','second')]
            boxes=[[[arb(z)+arb(0,arb(r)) for z in x] for x,r in zip(v['centres'],v['halfwidths'])] for v in c]
            summary['overlap']=[all(x.overlaps(y) for x,y in zip(i,j)) for i,j in zip(*boxes)]
            if not all(summary['overlap']):raise RuntimeError('matching boxes do not overlap')
            summary['status']='PASS_EXECUTION_NOT_FORMAL_CODE_REVIEW'
        save()
    except Exception as e:
        summary['status']='FAIL_OR_BLOCKED';summary['error']=repr(e);save();raise
    finally:
        with zipfile.ZipFile(str(out)+'.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
            for f in sorted(out.rglob('*')):
                if f.is_file() and f.suffix!='.pkl' and '__pycache__' not in f.parts: z.write(f,f.relative_to(out))
        print('RESULTADOS:',str(out)+'.zip')
if __name__=='__main__':main()
