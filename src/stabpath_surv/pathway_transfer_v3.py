"""CASR-Surv: calibration-aware stable rank survival learning.
Additive to transfer v1/v2. All supervision is confined to the training split.
AC-ICAM is exploratory. A genuinely untouched cohort is required for confirmation.
"""
from __future__ import annotations
import argparse, hashlib, json
from dataclasses import dataclass, asdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from . import pathway_transfer as v1, pathway_transfer_v2 as v2

VERSION=3
ARMS=('B0_KM','B1_original_B3','B2_original_M5','M1_calibrated_gene','M2_calibrated_multiview','M3_bagged_gene','M4_bagged_multiview','M5_equal_fusion','M6_optimized_fusion','M7_CASR_Surv')
KM=ARMS[0]; PRIMARY=ARMS[-1]; SINGLE=ARMS[1:5]; BAG=ARMS[5:7]; BASE=ARMS[:7]
BRANCH={'gene':'B3_rank_gene_ridge','multi':'M5_stable_multiview'}
PENALTIES=(.1,1.,3.,10.,30.,100.); ORIGINAL=(.1,1.,10.); WEIGHTS=(0.,.25,.5,.75,1.); EPS=.01
TARGETS=dict(v2.TARGETS); GRID=v2.GRID; SCENARIOS=v2.SCENARIOS

@dataclass(frozen=True)
class Config:
    folds:int=5; repeats:int=2; inner:int=3; stability_draws:int=12; members:int=30; resamples:int=5; seed:int=2026
    def validate(self):
        if min(self.folds,self.inner,self.stability_draws,self.members,self.resamples)<2 or self.repeats<1: raise ValueError('Invalid protocol')
    def v2(self): return v2.Config(folds=self.folds,repeats=self.repeats,inner=self.inner,stability_draws=self.stability_draws,resamples=self.resamples,seed=self.seed)

def hashes():
    return {**v2.hashes(),'pathway_transfer_v3.py':v1.sha(Path(__file__))}

def file_hashes(root): return {p.name:v1.sha(p) for p in Path(root).iterdir() if p.is_file() and p.name not in ('manifest.json','model_manifest.json')}
def verify_files(root,files):
    for name,h in files.items():
        if v1.sha(Path(root)/name)!=h: raise ValueError('Artifact integrity failure: '+name)

def choose(rows,key,inner,original=False):
    """Require all inner folds supported; deterministic selection. No outer outcomes."""
    d=pd.DataFrame(rows); g=d.groupby(key).agg(c=('harrell_c','mean'),ib=('ibs_1_3y','mean'),nc=('harrell_c','count'),ni=('ibs_1_3y','count')).reset_index()
    g=g[g.nc==inner]
    if not original: g=g[g.ni==inner]
    if g.empty: raise ValueError('No fully supported inner candidates: '+key)
    if original: return float(g.sort_values(['c',key],ascending=[False,False]).iloc[0][key])
    g=g[g.c>=g.c.max()-EPS-1e-12]
    # prefer better C, then stronger penalty / larger weight in exact ties
    return float(g.sort_values(['ib','c',key],ascending=[True,False,False]).iloc[0][key])

def fit_prepared(branch,rec,z,t,e,lam,cfg,seed):
    m=v2.fit_prepared(BRANCH[branch],rec,z,t,e,lam,cfg.v2(),seed)
    if not m['solver']['converged']: raise RuntimeError('Cox convergence failed: '+str(m['solver']))
    return m

def prepared(f,t,e,branch,cfg,seed): return v2.prepare(f,t,e,BRANCH[branch],cfg.v2(),seed)

def bag_prepared(f,t,e,branch,cfg,seed):
    # Sampling paired across branches, selection and scaling repeated per bootstrap.
    for j in range(cfg.members):
        ix=v2.bootstrap_sample(e,seed+1009*(j+1)); ts,es=t[ix],e[ix]
        rec,z=prepared(v2.subset(f,ix),ts,es,branch,cfg,seed+7919*(j+1))
        yield rec,z,ts,es

def mean_prediction(models,f):
    return np.mean([v2.predict(m,f) for m in models],axis=0)

def candidates(f,t,e,fv,cfg,seed):
    """Actual single and full bagged candidates on each inner training split.
    Reuse selected features across penalties, never across splits or bootstrap draws.
    """
    out={}
    for branch in BRANCH:
        rec,z=prepared(f,t,e,branch,cfg,seed)
        out[('single',branch)]={lam:v2.predict(fit_prepared(branch,rec,z,t,e,lam,cfg,seed),fv) for lam in PENALTIES}
        acc={lam:0. for lam in PENALTIES}
        for rec,z,ts,es in bag_prepared(f,t,e,branch,cfg,seed+300000):
            for lam in PENALTIES:
                acc[lam]+=v2.predict(fit_prepared(branch,rec,z,ts,es,lam,cfg,seed),fv)/cfg.members
        out[('bag',branch)]=acc
    return out

def tune(f,t,e,cfg,seed):
    """Fold-local predictions; fusion/shrinkage selection on inner predictions only.
    The outer evaluation assesses the entire sequential selection procedure.
    """
    if min(np.bincount(e))<cfg.inner: raise ValueError('Insufficient inner events')
    rows=[]; cache=[]
    for j,(tr,va) in enumerate(StratifiedKFold(cfg.inner,shuffle=True,random_state=seed).split(t,e)):
        ft,fv=v2.subset(f,tr),v2.subset(f,va); ts,es=t[tr],e[tr]; tv,ev=t[va],e[va]
        pred=candidates(ft,ts,es,fv,cfg,seed+100*j); km=np.tile(v2.km(ts,es),(len(va),1)); cache.append((tv,ev,pred,km))
        for arm,kind,branch,grid in [(ARMS[1],'single','gene',ORIGINAL),(ARMS[2],'single','multi',ORIGINAL),(ARMS[3],'single','gene',PENALTIES),(ARMS[4],'single','multi',PENALTIES),(ARMS[5],'bag','gene',PENALTIES),(ARMS[6],'bag','multi',PENALTIES)]:
            for lam in grid:
                m=v1.metrics(tv,ev,pred[kind,branch][lam]); rows.append(dict(arm=arm,inner_fold=j+1,stage='penalty',value=lam,harrell_c=m['harrell_c'],ibs_1_3y=m['ibs_1_3y'],members=cfg.members if kind=='bag' else 1,all_converged=True))
    best={a:choose([r for r in rows if r['arm']==a],'value',cfg.inner,a in ARMS[1:3]) for a in ARMS[1:7]}
    def fusion(pred,w): return w*pred['bag','gene'][best[ARMS[5]]]+(1-w)*pred['bag','multi'][best[ARMS[6]]]
    for j,(tv,ev,pred,km) in enumerate(cache):
        for w in WEIGHTS:
            m=v1.metrics(tv,ev,fusion(pred,w)); rows.append(dict(arm=ARMS[8],inner_fold=j+1,stage='fusion',value=w,harrell_c=m['harrell_c'],ibs_1_3y=m['ibs_1_3y']))
    w=choose([r for r in rows if r['stage']=='fusion'],'value',cfg.inner)
    for j,(tv,ev,pred,km) in enumerate(cache):
        for alpha in WEIGHTS:
            m=v1.metrics(tv,ev,alpha*fusion(pred,w)+(1-alpha)*km); rows.append(dict(arm=PRIMARY,inner_fold=j+1,stage='shrinkage',value=alpha,harrell_c=m['harrell_c'],ibs_1_3y=m['ibs_1_3y']))
    alpha=choose([r for r in rows if r['stage']=='shrinkage'],'value',cfg.inner)
    selected={**best,ARMS[8]:w,PRIMARY:alpha}; df=pd.DataFrame(rows); df['selected']=[r.value==selected[r.arm] for r in df.itertuples()]
    return dict(penalties=best,w=w,alpha=alpha),df

def fit_bundle(f,t,e,cfg,params,seed):
    """One full refit of all base arms; fusion arms share their base members."""
    models={KM:[dict(arm=KM,features=[],curve=v2.km(t,e),solver={'message':'closed form'})]}
    for branch,original,cal,bag in [('gene',ARMS[1],ARMS[3],ARMS[5]),('multi',ARMS[2],ARMS[4],ARMS[6])]:
        rec,z=prepared(f,t,e,branch,cfg,seed)
        for arm in (original,cal): models[arm]=[fit_prepared(branch,rec,z,t,e,params['penalties'][arm],cfg,seed)]
        models[bag]=[fit_prepared(branch,rec,z,ts,es,params['penalties'][bag],cfg,seed) for rec,z,ts,es in bag_prepared(f,t,e,branch,cfg,seed+300000)]
    return dict(params=params,models=models)

def predict(bundle,f):
    s={a:mean_prediction(ms,f) for a,ms in bundle['models'].items()}; g,p=s[ARMS[5]],s[ARMS[6]]; w=bundle['params']['w']; a=bundle['params']['alpha']
    s[ARMS[7]]=.5*(g+p); s[ARMS[8]]=w*g+(1-w)*p; s[PRIMARY]=a*s[ARMS[8]]+(1-a)*s[KM]
    for x in s.values():
        if not np.isfinite(x).all() or (x<0).any() or (x>1+1e-12).any() or (np.diff(x,axis=1)>1e-10).any(): raise ValueError('Invalid survival curve')
    return s

def refits(f,t,e,cfg,params,seed):
    # Independent subsamples + independent bootstrap draws; same samples across arms.
    # Conditional on selected hyperparameters/weights, not a full retuning audit.
    for j in range(cfg.resamples):
        ix=v2.rng_sample(e,seed+777+j)
        yield fit_bundle(v2.subset(f,ix),t[ix],e[ix],cfg,params,seed+1000000+10000*j)

def audit(bundle,plan,**meta):
    rows=[]; solvers=[]; names={v:v2.names_for(plan,v) for v in ('gene','pathway','pair','contrast')}
    for arm,ms in bundle['models'].items():
        for j,m in enumerate(ms):
            solvers.append(dict(**meta,arm=arm,member=j+1,penalty=m.get('penalty'),**m['solver']))
            for r,beta in zip(m['features'],m.get('beta',[])):
                name=names[r['view']][r['index']]; symbol=plan['gene_symbols'][r['index']] if r['view']=='gene' else None
                if r['view']=='pair': symbol=' > '.join(plan['gene_symbols'][k] for k in plan['pairs'][r['index']])
                rows.append(dict(**meta,arm=arm,member=j+1,name=name,symbol=symbol,beta=float(beta),**r))
    return rows,solvers

def selection_summary(rows):
    d=pd.DataFrame(rows)
    if d.empty: return d
    # denominator includes every fitted member per arm/partition; all have >=1 feature.
    idcols=[c for c in ('repeat','fold','refit','member') if c in d]
    denom=d[['arm',*idcols]].drop_duplicates().groupby('arm').size()
    a=d.groupby(['arm','view','index','name'],dropna=False).agg(selected_count=('beta','size'),mean_beta=('beta','mean'),positive_fraction=('beta',lambda z:float((z>0).mean()))).reset_index()
    a['selection_fraction']=a.selected_count/a.arm.map(denom); return a.sort_values(['arm','selection_fraction'],ascending=[True,False])

def compare_folds(df):
    rows=[]
    for scenario,g in df.groupby('scenario'):
        for metric in ('harrell_c','ibs_1_3y','brier_skill_vs_KM'):
            pivot=g.pivot(index=['repeat','fold'],columns='arm',values=metric)
            for a in ARMS[:-1]:
                z=(pivot[PRIMARY]-pivot[a]).dropna().to_numpy(); n=len(z); mean=v2.finite_mean(z); ratio=float((g.n/g.n_train).mean()); se=float(z.std(ddof=1)*np.sqrt(1/n+ratio)) if n>1 else np.nan; q=student_t.ppf(.975,n-1) if n>1 else np.nan
                rows.append(dict(scenario=scenario,metric=metric,comparison=PRIMARY+'_minus_'+a,n_pairs=n,mean_difference=mean,approx_corrected_ci_low=mean-q*se,approx_corrected_ci_high=mean+q*se))
    return pd.DataFrame(rows)

def targets(df,external=False):
    d=df[df.arm==PRIMARY]; rho=v2.finite_mean(d.mean_resample_rho); valid=bool((d.valid_resample_pairs==d.total_resample_pairs).all() and (d.total_resample_pairs>0).all()); c=v2.finite_mean(d.harrell_c); skill=v2.finite_mean(d.brier_skill_vs_KM)
    return dict(targets=TARGETS,mean_c=c,mean_brier_skill=skill,mean_resample_rho=rho,all_stability_pairs_valid=valid,c_target_met=bool(c>=.58),skill_target_met=bool(skill>=.02),stability_target_met=bool(valid and rho>=.85),evaluation='exploratory external' if external else 'internal developmental',confirmation_requires_untouched_cohort=True)

def inputs(dev,gmt,universe):
    x,u,p,t,e,path,m=v2.load_inputs(dev,gmt,universe); provenance=dict(development_expression_sha256=m['development_expression_sha256'],development_clinical_sha256=v1.sha(Path(dev)/v1.DEV_CLINICAL),gmt_sha256=m['gmt_sha256'],universe_manifest_sha256=v1.sha(Path(universe)/'manifest.json'),universe_sha256=m['universe_sha256']); return x,u,p,t,e,path,m,provenance

def cv(dev,gmt,universe,out,cfg):
    cfg.validate(); x,u,p,t,e,path,m,prov=inputs(dev,gmt,universe); out=v1.fresh(out); plan=v2.plan_features(u,path,cfg.seed); v1.json_write(out/'feature_plan.json',plan); f=v2.features(x,plan,False)
    scores=[]; preds=[]; tune_rows=[]; selections=[]; solvers=[]; refit_solvers=[]; refit_selections=[]; oof=np.full((cfg.repeats,len(ARMS),len(t),len(GRID)),np.nan)
    if min(np.bincount(e))<cfg.folds: raise ValueError('Insufficient outer events')
    for k,(tr,te) in enumerate(RepeatedStratifiedKFold(n_splits=cfg.folds,n_repeats=cfg.repeats,random_state=cfg.seed).split(t,e)):
        repeat,fold=divmod(k,cfg.folds); meta=dict(repeat=repeat+1,fold=fold+1); seed=cfg.seed+10000*k; ft=v2.subset(f,tr); ts,es=t[tr],e[tr]; tt,et=t[te],e[te]
        params,inner=tune(ft,ts,es,cfg,seed); tune_rows.append(inner.assign(**meta)); bundle=fit_bundle(ft,ts,es,cfg,params,seed); r,s=audit(bundle,plan,**meta); selections.extend(r); solvers.extend(s)
        fx=v2.subset(f,te); clean=predict(bundle,fx); refpred=[]
        for j,b in enumerate(refits(ft,ts,es,cfg,params,seed)):
            refpred.append(predict(b,fx)); rr,ss=audit(b,plan,**meta,refit=j+1); refit_selections.extend(rr); refit_solvers.extend(ss)
        stats={a:v2.stability([z[a] for z in refpred]) for a in ARMS}
        for scenario,xx in v2.stress(x[tr],x[te],seed).items():
            curves=clean if scenario=='clean' else predict(bundle,v2.features(xx,plan,False))
            for ai,a in enumerate(ARMS):
                s=curves[a]; risk=1-s[:,-1]; r0=1-clean[a][:,-1]; scores.append(dict(**meta,arm=a,scenario=scenario,n=len(te),n_train=len(tr),events=int(et.sum()),**v2.diagnostics(tt,et,s,curves[KM]),**(stats[a] if scenario=='clean' else {}),risk_rho_vs_clean=v2.safe_rho(risk,r0),mean_abs_risk_change=float(np.abs(risk-r0).mean()),gene_weight=params['w'],individualized_weight=params['alpha']))
                for j,i in enumerate(te): preds.append(dict(**meta,arm=a,scenario=scenario,patient_id=p[i],time_days=t[i],event=e[i],risk_3y=risk[j],survival_1y=s[j,0],survival_2y=s[j,12],survival_3y=s[j,-1]))
                if scenario=='clean': oof[repeat,ai,te]=s
        pd.DataFrame(scores).to_csv(out/'fold_metrics.csv',index=False); pd.concat(tune_rows,ignore_index=True).to_csv(out/'inner_tuning.csv',index=False); print('[cv]',meta,params,flush=True)
    if not np.isfinite(oof).all(): raise ValueError('Incomplete OOF predictions')
    df=pd.DataFrame(scores); cols=['harrell_c','mean_auc_1_2_3y','ibs_1_3y','brier_skill_vs_KM','risk_sd','risk_range','individualization_ibs_gain','mean_resample_rho','valid_resample_pairs','mean_resample_risk_sd','risk_rho_vs_clean','mean_abs_risk_change','near_constant_flag']; summary=df.groupby(['arm','scenario'])[cols].agg(['mean','std','count']); summary.columns=['_'.join(a) for a in summary.columns]; summary.reset_index().to_csv(out/'cv_summary.csv',index=False)
    compare_folds(df).to_csv(out/'paired_differences.csv',index=False); pd.DataFrame(preds).to_csv(out/'oof_predictions.csv',index=False); pd.DataFrame(selections).to_csv(out/'selected_features.csv',index=False); selection_summary(selections).to_csv(out/'feature_frequency.csv',index=False); pd.DataFrame(solvers).to_csv(out/'solver_diagnostics.csv',index=False); pd.DataFrame(refit_solvers).to_csv(out/'resample_solver_diagnostics.csv',index=False); selection_summary(refit_selections).to_csv(out/'resample_feature_frequency.csv',index=False)
    np.savez_compressed(out/'oof_clean_grid.npz',survival=oof,patient_ids=p,grid_days=GRID,arms=np.array(ARMS)); v1.json_write(out/'targets.json',targets(df[df.scenario=='clean'])); v1.json_write(out/'manifest.json',dict(version=VERSION,completed=True,config=asdict(cfg),default_protocol=cfg==Config(),primary=PRIMARY,arms=ARMS,hashes=hashes(),**prov,result_hashes=file_hashes(out),patients=len(t),events=int(e.sum()),external_values_used=False,external_outcomes_used_in_fit=False,AC_ICAM_prior_results_informed_design=True,stability='independent ensemble refits conditional on selected hyperparameters',confirmation_requires_untouched_cohort=True)); return out

def lock(dev,gmt,universe,cvdir,out):
    cvdir=Path(cvdir); cm=json.loads((cvdir/'manifest.json').read_text()); x,u,p,t,e,path,m,prov=inputs(dev,gmt,universe)
    if not cm['completed'] or cm['version']!=VERSION or cm['hashes']!=hashes() or any(cm[k]!=v for k,v in prov.items()): raise ValueError('CV input/code integrity failure')
    verify_files(cvdir,cm['result_hashes']); cfg=Config(**cm['config']); cfg.validate(); plan=json.loads((cvdir/'feature_plan.json').read_text()); out=v1.fresh(out); f=v2.features(x,plan,False); seed=cfg.seed+999999
    params,inner=tune(f,t,e,cfg,seed); inner.to_csv(out/'final_inner_tuning.csv',index=False); bundle=fit_bundle(f,t,e,cfg,params,seed); subs=list(refits(f,t,e,cfg,params,seed)); v1.json_write(out/'bundle.json',bundle); v1.json_write(out/'resample_bundles.json',subs); v1.json_write(out/'feature_plan.json',plan); u.to_csv(out/'universe.csv',index=False); v1.json_write(out/'development_ids.json',[hashlib.sha256(a.encode()).hexdigest() for a in p]); r,s=audit(bundle,plan); pd.DataFrame(r).to_csv(out/'selected_features.csv',index=False); selection_summary(r).to_csv(out/'feature_frequency.csv',index=False); pd.DataFrame(s).to_csv(out/'solver_diagnostics.csv',index=False)
    v1.json_write(out/'model_manifest.json',dict(version=VERSION,locked=True,primary=PRIMARY,arms=ARMS,config=asdict(cfg),default_protocol=cfg==Config(),hashes=hashes(),files=file_hashes(out),params=params,universe_source=m,cv_manifest_sha256=v1.sha(cvdir/'manifest.json'),patients=len(t),events=int(e.sum()),external_outcomes_used_in_fit=False,AC_ICAM_exploratory=True,confirmation_requires_untouched_cohort=True,stability='conditional on selected hyperparameters')); return out

def bootstrap(t,e,curves,reps):
    keys=('harrell_c','auc_1y','auc_2y','auc_3y','mean_auc_1_2_3y','ibs_1_3y','brier_skill_vs_KM'); rng=np.random.default_rng(2026)
    def calc(ix):
        met={a:v1.metrics(t[ix],e[ix],s[ix]) for a,s in curves.items()}; base=met[KM]['ibs_1_3y']
        for m in met.values(): m['brier_skill_vs_KM']=1-m['ibs_1_3y']/base if base>0 else np.nan
        for a in curves:
            if a!=PRIMARY: met[PRIMARY+'_minus_'+a]={k:met[PRIMARY][k]-met[a][k] for k in keys}
        return met
    point=calc(np.arange(len(t))); vals={a:{k:[] for k in keys} for a in point}
    for _ in range(reps):
        m=calc(rng.integers(0,len(t),len(t)))
        for a in vals:
            for k in keys: vals[a][k].append(m[a][k])
    rows=[]
    for a,items in vals.items():
        for k,z in items.items():
            z=np.asarray(z); z=z[np.isfinite(z)]; ci=np.quantile(z,[.025,.975]) if len(z)>=max(30,reps*.8) else [np.nan,np.nan]; rows.append(dict(arm_or_difference=a,metric=k,estimate=point[a][k],bootstrap_requested=reps,bootstrap_valid=len(z),ci_low=ci[0],ci_high=ci[1]))
    return pd.DataFrame(rows)

def load_locked(root):
    root=Path(root); m=json.loads((root/'model_manifest.json').read_text())
    if m['version']!=VERSION or not m['locked'] or m['hashes']!=hashes(): raise ValueError('Locked code integrity failure')
    verify_files(root,m['files']); u=pd.read_csv(root/'universe.csv',dtype=str); plan=json.loads((root/'feature_plan.json').read_text())
    if plan['gene_ids']!=u.ensembl_id.tolist(): raise ValueError('Gene order mismatch')
    b=json.loads((root/'bundle.json').read_text()); subs=json.loads((root/'resample_bundles.json').read_text()); return m,u,plan,b,subs

def evaluate(modeldir,external,out,note,reps=1000):
    root=Path(modeldir); external=Path(external); m,u,plan,b,subs=load_locked(root)
    if not note.strip() or reps<30: raise ValueError('Need endpoint note and >=30 bootstraps')
    if v1.sha(external/v1.EXT_EXPRESSION)!=m['universe_source']['external_expression_sha256']: raise ValueError('AC-ICAM assay source changed')
    x,p,t,e,excluded,_=v1.read_external(external,u); v1.check_unique(p.tolist(),'external patient IDs'); dev=set(json.loads((root/'development_ids.json').read_text()))
    if any(hashlib.sha256(a.encode()).hexdigest() in dev for a in p): raise ValueError('Overlapping patient IDs')
    coverage=np.isfinite(x).all(0); pc=[coverage[ix].mean() for ix in plan['members']]
    if coverage.mean()<.95 or min(pc)<.5: raise ValueError('External coverage below gate')
    f=v2.features(x,plan,False); selection=[]
    for k,bundle in enumerate([b,*subs]):
        for a,ms in bundle['models'].items():
            for j,model in enumerate(ms):
                avail=[np.isfinite(f[r['view']][:,r['index']]).mean() for r in model['features']]
                if avail and np.mean(avail)<.95: raise ValueError('Selected feature coverage below gate: '+a)
                for r,q in zip(model['features'],avail): selection.append(dict(refit=k,arm=a,member=j+1,view=r['view'],index=r['index'],coverage=q))
    out=v1.fresh(out); curves=predict(b,f); res=[predict(z,f) for z in subs]; rows=[]; predictions=[]; calibration=[]
    for a,s in curves.items():
        rows.append(dict(arm=a,n=len(t),events=int(e.sum()),**v2.diagnostics(t,e,s,curves[KM]),**v2.stability([z[a] for z in res])))
        for j in (0,12,24): calibration.append(dict(arm=a,horizon_days=GRID[j],mean_prediction=s[:,j].mean(),observed_km=v1.observed_survival(t,e,GRID[j]),sd_prediction=s[:,j].std()))
        for i in range(len(t)): predictions.append(dict(arm=a,patient_id=p[i],time_days=t[i],event=e[i],risk_3y=1-s[i,-1],survival_1y=s[i,0],survival_2y=s[i,12],survival_3y=s[i,-1]))
    df=pd.DataFrame(rows); df.to_csv(out/'external_metrics.csv',index=False); pd.DataFrame(predictions).to_csv(out/'external_predictions.csv',index=False); pd.DataFrame(calibration).to_csv(out/'external_calibration.csv',index=False); pd.DataFrame(selection).to_csv(out/'external_feature_coverage.csv',index=False); u.assign(observed=coverage).to_csv(out/'external_gene_coverage.csv',index=False); pd.DataFrame({'pathway':plan['pathways'],'coverage':pc}).to_csv(out/'external_pathway_coverage.csv',index=False); np.savez_compressed(out/'external_survival_grid.npz',patient_ids=p,grid_days=GRID,**curves); bootstrap(t,e,curves,reps).to_csv(out/'external_bootstrap.csv',index=False); v1.json_write(out/'targets.json',targets(df,True))
    v1.json_write(out/'manifest.json',dict(version=VERSION,completed=True,primary=PRIMARY,design='AC-ICAM exploratory; prior outcomes informed design',confirmation_requires_untouched_cohort=True,endpoint_note=note,endpoint_equivalence_verified_by_code=False,external_outcomes_used='evaluation only; no fitting or recalibration',n=len(t),events=int(e.sum()),excluded=excluded,universe_coverage=coverage.mean(),min_pathway_coverage=min(pc),patient_id_overlap=0,independence_note='Distinct IDs do not prove independence',locked_model_sha256=v1.sha(root/'model_manifest.json'),external_file_sha256={k:v1.sha(external/k) for k in (v1.EXT_EXPRESSION,v1.EXT_SAMPLE,v1.EXT_PATIENT)},bootstrap_reps=reps,result_hashes=file_hashes(out))); return out

def main():
    parser=argparse.ArgumentParser(description=__doc__); sub=parser.add_subparsers(dest='command',required=True)
    for cmd in ('cv','lock','evaluate'):
        p=sub.add_parser(cmd); p.add_argument('--out',required=True)
        if cmd!='evaluate':
            p.add_argument('--development-dir',default='data/processed'); p.add_argument('--gmt',default='data/pathways/ReactomePathways.gmt'); p.add_argument('--universe',default='results/pathway_transfer_v1/universe')
        if cmd=='cv':
            for k,v in asdict(Config()).items(): p.add_argument('--'+k.replace('_','-'),type=int,default=v)
        if cmd=='lock': p.add_argument('--cv-dir',required=True)
        if cmd=='evaluate':
            p.add_argument('--model-dir',required=True); p.add_argument('--external-dir',default='data/external/_staging/cbioportal_datahub/public/coad_silu_2022'); p.add_argument('--os-origin-note',required=True); p.add_argument('--bootstrap-reps',type=int,default=1000)
    a=parser.parse_args()
    if a.command=='cv': cv(a.development_dir,a.gmt,a.universe,a.out,Config(**{k:getattr(a,k) for k in asdict(Config())}))
    elif a.command=='lock': lock(a.development_dir,a.gmt,a.universe,a.cv_dir,a.out)
    else: evaluate(a.model_dir,a.external_dir,a.out,a.os_origin_note,a.bootstrap_reps)

if __name__=='__main__': main()
