"""F005: audit source catalogue and compare polynomial models on identical held-out groups."""
import argparse, csv, itertools, json, hashlib, math
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from pathlib import Path
import numpy as np
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler, PolynomialFeatures

TARGETS=['Im_t0','Re_C','Im_C','Re_D','Im_D']
NUMS=['T','Re_t0','Im_t0','Re_C','Im_C','Re_D','Im_D','scan_radius','fit_resid_log10','D_agreement_log10','x_at_Re_t0','y_at_Re_t0','z_at_Re_t0']

def canonical(w):
    mir=w.translate(str.maketrans('AB','BA'))
    return min(x[i:]+x[:i] for x in [w,mir] for i in range(len(w)))
def primitive(w): return all(w!=w[:k]*(len(w)//k) for k in range(1,len(w)) if len(w)%k==0)
def classes(): return {canonical(''.join(w)) for n in range(2,11) for w in itertools.product('AB',repeat=n) if len(set(w))==2 and primitive(''.join(w))}
def require(cond,msg):
    if not cond: raise ValueError(msg)
def write_csv(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def audit(path):
    with path.open(newline='') as f: rows=list(csv.DictReader(f))
    require(len(rows)==957,f'Expected 957 rows, got {len(rows)}')
    require(set(NUMS+['word','found_word','sign'])<=set(rows[0]),'schema mismatch')
    groups=[]; per=defaultdict(list)
    with localcontext() as ctx:
        ctx.prec=60
        for i,r in enumerate(rows):
            w=r['word']; require(2<=len(w)<=10 and set(w)=={'A','B'} and primitive(w),f'nonprimitive word {w}')
            require(w==r['found_word'],f'word mismatch {i}')
            g=canonical(w); groups.append(g)
            for c in NUMS:
                d=Decimal(r[c]); require(d.is_finite() or (c in ['fit_resid_log10','D_agreement_log10'] and d==Decimal('-Infinity')),f'nonfinite {c} row {i}')
            require(Decimal(r['T'])>0 and Decimal(r['Im_t0'])>0 and Decimal(r['Im_D'])>0,f'sign or period {i}')
            require(r['sign'] in ['1','-1','+1'],f'bad sign {i}')
            per[g].append(r)
        require(set(groups)==classes(),'symbolic class set mismatch')
        require(len(set((canonical(r['word']),r['Re_t0'],r['Im_t0']) for r in rows))==len(rows),'exact duplicate')
        d0=min(Decimal(r['Im_D']) for r in rows); d1=max(Decimal(r['Im_D']) for r in rows)
        rel=min(Decimal(r['Im_D'])/(Decimal(r['Re_D'])**2+Decimal(r['Im_D'])**2).sqrt() for r in rows)
        dup=[]; periods=[]
        for g,rs in sorted(per.items()):
            Ts={Decimal(r['T']) for r in rs}; require(len(Ts)==1,f'inconsistent period for {g}'); T=next(iter(Ts)); periods.append({'word':g,'T':str(T),'n_detected':len(rs)})
            for i,a in enumerate(rs):
                for b in rs[i+1:]:
                    phase=(abs(Decimal(a['Re_t0'])-Decimal(b['Re_t0']))%T); phase=min(phase,T-phase)
                    dist=(phase**2+(Decimal(a['Im_t0'])-Decimal(b['Im_t0']))**2).sqrt()
                    if dist<Decimal('0.00004539993'): dup.append({'word':g,'phase_a':a['Re_t0'],'phase_b':b['Re_t0'],'distance':str(dist),'below_1e-10':dist<Decimal('1e-10')})
        stats={'rows':len(rows),'groups':len(per),'counts_by_length':dict(sorted(Counter(map(len,per)).items())), 'min_ImD':str(d0),'max_ImD':str(d1),'min_ImD_over_absD':str(rel),'min_Imt0':str(min(Decimal(r['Im_t0']) for r in rows)),'max_Imt0':str(max(Decimal(r['Im_t0']) for r in rows)),'max_fit_resid_log10':str(max(Decimal(r['fit_resid_log10']) for r in rows)),'max_D_agreement_log10':str(max(Decimal(r['D_agreement_log10']) for r in rows)), 'pairs_below_exp_minus_10':len(dup),'pairs_below_1e-10':sum(d['below_1e-10'] for d in dup),'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    return rows,np.array(groups),stats,periods,dup

def fit(x,y,tr,te,degree):
    sc=StandardScaler().fit(x[tr]); poly=PolynomialFeatures(degree=degree,include_bias=False)
    atr=poly.fit_transform(sc.transform(x[tr])); ate=poly.transform(sc.transform(x[te])); sc2=StandardScaler().fit(atr)
    atr=sc2.transform(atr); ate=sc2.transform(ate)
    atr=np.column_stack((np.ones(len(tr)),atr)); ate=np.column_stack((np.ones(len(te)),ate))
    mean=y[tr].mean(); coeff,_,rank,sing=np.linalg.lstsq(atr,y[tr]-mean,rcond=None)
    pred=mean+ate@coeff; cond=float(sing[0]/sing[-1]) if sing[-1]>0 else math.inf
    return pred,int(rank),atr.shape[1],cond

def metrics(err,groups):
    by=[err[groups==g] for g in np.unique(groups)]
    return {'RMSE':float(np.sqrt(np.mean(err**2))),'MAE':float(np.mean(np.abs(err))),'max_abs_error':float(np.max(np.abs(err))),'group_equal_RMSE':float(np.sqrt(np.mean([np.mean(z**2) for z in by]))),'group_equal_MAE':float(np.mean([np.mean(np.abs(z)) for z in by]))}

def analyse(rows,groups,out,frozen_folds=None):
    data={k:np.array([float(r[k]) for r in rows]) for k in NUMS}; X={'Im_t0':data['Im_t0'][:,None],'abs_x':np.abs(data['x_at_Re_t0'])[:,None],'abs_x_z':np.column_stack((np.abs(data['x_at_Re_t0']),data['z_at_Re_t0']))}
    if frozen_folds is None:
        splits=list(GroupKFold(n_splits=5).split(X['abs_x_z'],groups=groups))
    else:
        with frozen_folds.open(newline='') as f: saved=list(csv.DictReader(f))
        require(len(saved)==len(rows),'frozen fold length mismatch')
        require(all(int(v['row'])==i and v['word']==rows[i]['word'] and v['canonical_word']==groups[i] for i,v in enumerate(saved)),'frozen row identity mismatch')
        assignment=np.array([int(v['fold']) for v in saved]); require(set(assignment)==set(range(5)),'invalid frozen fold labels')
        splits=[(np.flatnonzero(assignment!=f),np.flatnonzero(assignment==f)) for f in range(5)]
    folds=np.full(len(rows),-1)
    for f,(tr,te) in enumerate(splits):
        require(not(set(groups[tr])&set(groups[te])),'group leakage'); folds[te]=f
    require(np.all(folds>=0),'incomplete folds')
    write_csv(out/'folds.csv',[{'row':i,'word':r['word'],'canonical_word':groups[i],'fold':int(folds[i])} for i,r in enumerate(rows)])
    results=[]; per_fold=[]; preds=[]; length10=[]
    for model,x in X.items():
        for target in TARGETS:
            if model==target: continue
            y=data[target]
            for degree in range(1,9):
                pred=np.full(len(y),np.nan); ranks=[]; conds=[]
                for f,(tr,te) in enumerate(splits):
                    yp,rank,p,cond=fit(x,y,tr,te,degree); pred[te]=yp;ranks.append(rank);conds.append(cond)
                    per_fold.append(dict(model=model,target=target,degree=degree,fold=f,n_train=len(tr),n_test=len(te),n_coeff=p,rank=rank,condition=cond,**metrics(yp-y[te],groups[te])))
                require(np.all(np.isfinite(pred)),'nonfinite prediction')
                results.append(dict(model=model,target=target,degree=degree,n_coeff=p,min_rank=min(ranks),max_condition=max(conds),**metrics(pred-y,groups)))
                if degree in [7,8]:
                    preds.extend(dict(model=model,target=target,degree=degree,row=i,word=groups[i],fold=int(folds[i]),observed=float(y[i]),predicted=float(pred[i]),error=float(pred[i]-y[i])) for i in range(len(y)))
                    tr=np.flatnonzero(np.array([len(g)<10 for g in groups]));te=np.flatnonzero(np.array([len(g)==10 for g in groups])); yp,rank,p,cond=fit(x,y,tr,te,degree)
                    length10.append(dict(model=model,target=target,degree=degree,n_coeff=p,rank=rank,condition=cond,**metrics(yp-y[te],groups[te])))
    write_csv(out/'cv_metrics.csv',results);write_csv(out/'cv_by_fold.csv',per_fold);write_csv(out/'cv_predictions_degree7_8.csv',preds);write_csv(out/'length10_holdout.csv',length10)
    return len(results)

def main():
    p=argparse.ArgumentParser();p.add_argument('csv',type=Path);p.add_argument('out',type=Path);p.add_argument('--folds',type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    rows,groups,stats,periods,dup=audit(a.csv); (a.out/'catalog_summary.json').write_text(json.dumps(stats,indent=2)+'\n');write_csv(a.out/'orbit_periods.csv',periods)
    if dup:write_csv(a.out/'near_duplicate_pairs.csv',dup)
    n=analyse(rows,groups,a.out,a.folds);print(json.dumps(stats,indent=2));print('CV models:',n,'(no automatic model selection; compare fixed degrees and sensitivity)')
if __name__=='__main__':main()
