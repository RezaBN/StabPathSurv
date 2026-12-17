"""StabPathSurv-Transfer v2: nested, pathway-first relative survival learning.
Requires the installed v1 patch; reads but never writes its universe or models.
AC-ICAM is exploratory, not a confirmatory external cohort.
"""
from __future__ import annotations
import argparse, hashlib, itertools, json, math
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
from scipy.stats import spearmanr, t as student_t
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
import torch
from torch import nn
from . import pathway_transfer as v1
from .features import _cox_score_z

VERSION=2
ARMS=('B0_KM','B1_piecewise','B2_abundance_ridge','B3_rank_gene_ridge','M1_pathway_ridge','M2_pathway_elastic','M3_gene_pair','M4_pathway_contrast','M5_stable_multiview','M6_multiview_mlp')
PRIMARY='M5_stable_multiview'; KM=ARMS[0]
GENOMIC=ARMS[2:]; EXTERNAL=tuple(a for a in ARMS if a!=ARMS[2])
GRID=v1.GRID.copy(); EDGES=np.array(v1.EDGES[:-1]+[np.inf])
TARGETS={'internal_harrell_c':.58,'external_brier_skill_fraction':.02,'mean_resample_rho':.85}
VIEWS={'B2_abundance_ridge':('abundance',),'B3_rank_gene_ridge':('gene',),'M1_pathway_ridge':('pathway',),'M2_pathway_elastic':('pathway',),'M3_gene_pair':('pair',),'M4_pathway_contrast':('contrast',),'M5_stable_multiview':('pathway','pair','contrast'),'M6_multiview_mlp':('pathway','pair','contrast')}
PENALTIES={a:([.01,.1,1.] if a in ('M2_pathway_elastic','M6_multiview_mlp') else [.1,1.,10.]) for a in GENOMIC}
SCENARIOS=('clean','monotone_scale','gene_specific_shift','missing_10pct','missing_20pct','missing_35pct','low_abundance_missing_20pct')

@dataclass(frozen=True)
class Config:
    folds:int=5; repeats:int=2; inner:int=3; stability_draws:int=12; resamples:int=5; mlp_epochs:int=60; seed:int=2026
    def validate(self):
        if min(self.folds,self.inner,self.stability_draws,self.resamples)<2 or min(self.repeats,self.mlp_epochs)<1: raise ValueError('Invalid CV/resampling configuration')


def hashes():
    root=Path(__file__).parent
    return {f:v1.sha(root/f) for f in ('pathway_transfer_v2.py','pathway_transfer.py','features.py')}

def rng_sample(e,seed,fraction=.8):
    rng=np.random.default_rng(seed)
    return np.sort(np.concatenate([rng.choice(np.flatnonzero(e==k),max(2,math.ceil(fraction*sum(e==k))),replace=False) for k in (0,1)]))

def bootstrap_sample(e,seed):
    rng=np.random.default_rng(seed)
    return np.sort(np.concatenate([rng.choice(np.flatnonzero(e==k),int(sum(e==k)),replace=True) for k in (0,1)]))

def safe_rho(a,b):
    if np.ptp(a)<=1e-12 or np.ptp(b)<=1e-12: return np.nan
    return float(spearmanr(a,b).statistic)

def finite_mean(x):
    a=np.asarray(x,float); return float(a[np.isfinite(a)].mean()) if np.isfinite(a).any() else np.nan

def plan_features(u,pathways,seed=2026):
    """Fixed annotation-only candidate set; no expression or outcomes."""
    lookup={s.upper():i for i,s in enumerate(u.gene_symbol)}
    names=[]; members=[]; seen=set()
    for name,genes in sorted(pathways.items()):
        ix=tuple(sorted({lookup[g] for g in genes if g in lookup}))
        if 8<=len(ix)<=250 and ix not in seen:
            names.append(name); members.append(list(ix)); seen.add(ix)
    if len(names)<3: raise ValueError('Need >=3 distinct eligible pathways (8–250 shared genes)')
    # Sample <=4 candidate pairs per pathway, then cap global pool at 4096.
    rng=np.random.default_rng(seed); pairs=set()
    for ix in members:
        choices=list(itertools.combinations(ix,2))
        for j in rng.choice(len(choices),min(4,len(choices)),replace=False): pairs.add(choices[j])
    pairs=sorted(pairs)
    if len(pairs)>4096: pairs=[pairs[i] for i in sorted(rng.choice(len(pairs),4096,replace=False))]
    # Contrasts: bounded random annotation-only partner choice, exclude strong overlap.
    contrasts=set(); sets=[set(ix) for ix in members]
    for i in range(len(names)):
        accepted=0
        for j in rng.permutation(len(names)):
            j=int(j)
            if i==j or len(sets[i]&sets[j])/len(sets[i]|sets[j])>.25: continue
            contrasts.add(tuple(sorted((i,j)))); accepted+=1
            if accepted==2: break
    contrasts=sorted(contrasts)
    if len(contrasts)>4096: contrasts=[contrasts[i] for i in sorted(rng.choice(len(contrasts),4096,replace=False))]
    if not pairs or not contrasts: raise ValueError('Empty relative feature pool')
    return dict(gene_ids=u.ensembl_id.tolist(),gene_symbols=u.gene_symbol.tolist(),pathways=names,members=members,pairs=pairs,contrasts=contrasts,annotation_seed=seed)

def names_for(plan,view):
    if view in ('gene','abundance'): return plan['gene_ids']
    if view=='pathway': return plan['pathways']
    if view=='pair': return [plan['gene_ids'][a]+' > '+plan['gene_ids'][b] for a,b in plan['pairs']]
    if view=='contrast': return [plan['pathways'][a]+' minus '+plan['pathways'][b] for a,b in plan['contrasts']]
    raise ValueError(view)

def features(x,plan,include_abundance=True):
    """Patient-local transform; independent of all other patients. NaN = unavailable."""
    x=np.asarray(x,float); r=v1.rank_transform(x)
    p=len(plan['members']); rows=np.repeat(np.arange(p),[len(a) for a in plan['members']]); cols=np.concatenate(plan['members'])
    mat=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(p,x.shape[1]))
    n=(mat@np.isfinite(r).T).T; s=(mat@np.nan_to_num(2*r-1,nan=0.).T).T
    total=np.array([len(a) for a in plan['members']]); a=np.full(n.shape,np.nan)
    np.divide(s,n,out=a,where=(n>=np.ceil(total*.5))&(n>0))
    i,j=np.array(plan['pairs'],int).T; q=x[:,i]-x[:,j]; b=np.where(np.isnan(q),np.nan,np.where(q>0,1.,np.where(q<0,0.,.5)))
    i,j=np.array(plan['contrasts'],int).T
    out={'gene':r,'pathway':a.astype(np.float32),'pair':b.astype(np.float32),'contrast':(a[:,i]-a[:,j]).astype(np.float32)}
    if include_abundance: out['abundance']=x.astype(np.float32)
    return out

def subset(f,ix): return {k:v[ix] for k,v in f.items()}

def score_z(z,t,e):
    # Exact same Breslow score at beta=0 as the original implementation.
    return np.nan_to_num(_cox_score_z(z,t,e),nan=0.,posinf=0.,neginf=0.)

def select_view(x,t,e,budget,stable,seed,draws):
    """Training-only scaling, univariate screening, sign-consensus and redundancy control."""
    if not np.isfinite(x).all(): raise ValueError('Clean development features must be finite')
    mu=x.mean(axis=0,dtype=np.float64); sd=x.std(axis=0,dtype=np.float64)
    ix=np.flatnonzero(sd>1e-6)
    if not len(ix): return [],np.empty((len(x),0))
    z=np.clip((x[:,ix]-mu[ix])/sd[ix],-8,8); full=score_z(z,t,e)
    freq=np.zeros(len(ix)); sign=np.zeros(len(ix)); pool=min(len(ix),budget*3)
    if stable:
        for k in range(draws):
            sub=bootstrap_sample(e,seed+1009*(k+1)); b=score_z(z[sub],t[sub],e[sub]); top=np.argsort(-np.abs(b),kind='stable')[:pool]
            freq[top]+=1; sign[top]+=(np.sign(b[top])==np.sign(full[top]))
        freq/=draws; sign/=draws
        order=np.lexsort((ix,-np.abs(full),-freq,-sign))
    else: order=np.argsort(-np.abs(full),kind='stable')
    picked=[]; centered=z-z.mean(axis=0); norm=np.linalg.norm(centered,axis=0); unit=centered/np.maximum(norm,1e-12)
    for i in order:
        if norm[i]<=1e-10: continue
        if picked and np.max(np.abs(unit[:,picked].T@unit[:,i]))>.95: continue
        picked.append(int(i))
        if len(picked)>=budget: break
    rec=[dict(index=int(ix[i]),mean=float(mu[ix[i]]),scale=float(sd[ix[i]]),score=float(full[i]),frequency=float(freq[i]) if stable else None,sign_frequency=float(sign[i]) if stable else None) for i in picked]
    return rec,z[:,picked]

def prepare(f,t,e,arm,cfg,seed):
    if arm not in GENOMIC: return [],np.empty((len(t),0))
    multi=arm in ('M5_stable_multiview','M6_multiview_mlp'); rec=[]; blocks=[]
    for k,view in enumerate(VIEWS[arm]):
        budget=12 if multi else (64 if view in ('abundance','gene') else 32)
        r,z=select_view(f[view],t,e,budget,multi,seed+31*k,cfg.stability_draws)
        for a in r: a['view']=view
        rec.extend(r); blocks.append(z)
    z=np.column_stack(blocks)
    if not z.shape[1]: raise ValueError('No variable selected features for '+arm)
    # Cross-view redundancy pruning (the same rule for M5/M6).
    if multi:
        c=z-z.mean(0); c/=np.maximum(np.linalg.norm(c,axis=0),1e-12); keep=[]
        for j in range(z.shape[1]):
            if not keep or np.max(np.abs(c[:,keep].T@c[:,j]))<=.95: keep.append(j)
        z=z[:,keep]; rec=[rec[j] for j in keep]
    return rec,z

def transform(f,rec):
    n=len(next(iter(f.values())))
    if not rec: return np.empty((n,0))
    z=np.column_stack([(f[r['view']][:,r['index']].astype(float)-r['mean'])/r['scale'] for r in rec]); return np.clip(np.nan_to_num(z,nan=0.),-8,8).astype(float)

def cox_objective(x,t,e):
    order=np.argsort(-t,kind='stable'); xx=x[order]; tt=t[order]; ee=e[order]
    ends=np.r_[np.flatnonzero(tt[1:]!=tt[:-1]),len(tt)-1]; starts=np.r_[0,ends[:-1]+1]; d=np.add.reduceat(ee,starts); mask=d>0; ends=ends[mask]; d=d[mask]; dx=xx.T@ee; ne=e.sum()
    def obj(beta):
        eta=xx@beta; shift=eta.max(); w=np.exp(eta-shift); sw=np.cumsum(w); sx=np.cumsum(w[:,None]*xx,axis=0)
        val=(d@(np.log(sw[ends])+shift)-dx@beta)/ne
        grad=((d[:,None]*sx[ends]/sw[ends,None]).sum(0)-dx)/ne
        return float(val),grad
    return obj

def fit_cox(x,t,e,lam,elastic=False):
    x=np.asarray(x,float); obj=cox_objective(x,t,e); p=x.shape[1]; l1=lam*.5 if elastic else 0.; l2=lam*(.5 if elastic else 1.)
    def smooth(b):
        v,g=obj(b); return v+.5*l2*(b@b),g+l2*b
    if elastic:
        def split(b):
            v,g=smooth(b[:p]-b[p:]); return v+l1*b.sum(),np.r_[g+l1,-g+l1]
        res=minimize(split,np.zeros(2*p),jac=True,method='L-BFGS-B',bounds=[(0,None)]*(2*p),options={'maxiter':400,'ftol':1e-11,'gtol':1e-7}); beta=res.x[:p]-res.x[p:]
    else:
        res=minimize(smooth,np.zeros(p),jac=True,method='L-BFGS-B',options={'maxiter':300,'ftol':1e-11,'gtol':1e-7}); beta=res.x
    if not np.isfinite(beta).all() or not np.isfinite(res.fun): raise ValueError('Nonfinite Cox solver result')
    return beta,dict(converged=bool(res.success),iterations=int(res.nit),message=str(res.message),objective=float(res.fun),nonzero=int((np.abs(beta)>1e-8).sum()))

def breslow(t,e,eta):
    eta=np.asarray(eta,float); center=float(eta.mean()); eta=eta-center
    times=np.unique(t[e==1]); h=np.cumsum([np.sum((t==s)&(e==1))/np.exp(np.clip(eta[t>=s],-50,50)).sum() for s in times]); return np.r_[0.,h][np.searchsorted(times,GRID,side='right')],center

def km(t,e):
    times,inv,n=np.unique(t,return_inverse=True,return_counts=True); d=np.bincount(inv,weights=e,minlength=len(times)); at=len(t)-np.r_[0,np.cumsum(n[:-1])]; return np.r_[1.,np.cumprod(1-d/at)][np.searchsorted(times,GRID,side='right')]

def exposure(t): return np.maximum(0,np.minimum(np.asarray(t)[:,None],EDGES[1:])-EDGES[:-1])

def piecewise(t,e):
    b=np.searchsorted(EDGES[1:],t,side='right'); d=np.bincount(b,weights=e,minlength=len(EDGES)-1); exp=exposure(t).sum(0); rate=np.divide(d,exp,out=np.zeros_like(exp),where=exp>0); return np.exp(-exposure(GRID)@rate)

def network(p): return nn.Sequential(nn.Linear(p,16),nn.Tanh(),nn.Linear(16,1))
def mlp_eta(model,z):
    with torch.no_grad(): return model(torch.tensor(z,dtype=torch.float32)).numpy().ravel().astype(float)

def fit_mlp(z,t,e,lam,cfg,seed):
    torch.manual_seed(seed); model=network(z.shape[1]); opt=torch.optim.AdamW(model.parameters(),lr=.01,weight_decay=0.)
    x=torch.tensor(z,dtype=torch.float32); risk=torch.tensor(t[None,:]>=t[:,None]); event=torch.tensor(e,dtype=torch.float32)
    for ep in range(cfg.mlp_epochs):
        opt.zero_grad(); eta=model(x).ravel(); denom=torch.logsumexp(eta[None,:].expand(len(t),-1).masked_fill(~risk,-torch.inf),dim=1); loss=((denom-eta)*event).sum()/event.sum()+.5*lam*sum((p*p).sum() for name,p in model.named_parameters() if 'weight' in name)
        if not torch.isfinite(loss): raise ValueError('MLP nonfinite loss')
        loss.backward(); torch.nn.utils.clip_grad_norm_(model.parameters(),5.); opt.step()
    return model,dict(converged=None,iterations=cfg.mlp_epochs,objective=float(loss.detach()),message='fixed epoch budget')

def fit_prepared(arm,rec,z,t,e,lam,cfg,seed):
    model=dict(arm=arm,features=rec,penalty=lam)
    if arm==KM or arm==ARMS[1]:
        model.update(curve=km(t,e) if arm==KM else piecewise(t,e),solver={'message':'closed form'}); return model
    if arm==ARMS[-1]:
        net,info=fit_mlp(z,t,e,lam,cfg,seed); eta=mlp_eta(net,z); model['weights']={k:v.detach().numpy().tolist() for k,v in net.state_dict().items()}
    else:
        beta,info=fit_cox(z,t,e,lam,arm=='M2_pathway_elastic'); eta=z@beta; model['beta']=beta
    h,center=breslow(t,e,eta); model.update(baseline=h,eta_center=center,solver=info,training_eta_sd=float(eta.std())); return model

def fit_arm(f,t,e,arm,lam,cfg,seed):
    rec,z=prepare(f,t,e,arm,cfg,seed); return fit_prepared(arm,rec,z,t,e,lam,cfg,seed)

def predict(model,f):
    z=transform(f,model['features'])
    if 'curve' in model: s=np.tile(model['curve'],(len(z),1))
    else:
        if 'weights' in model:
            net=network(z.shape[1]); net.load_state_dict({k:torch.tensor(v,dtype=torch.float32) for k,v in model['weights'].items()}); eta=mlp_eta(net,z)
        else: eta=z@np.asarray(model['beta'])
        s=np.exp(-np.exp(np.clip(eta-model['eta_center'],-50,50))[:,None]*np.asarray(model['baseline'])[None,:])
    if not np.isfinite(s).all() or (s<0).any() or (s>1).any() or (np.diff(s,axis=1)>1e-10).any(): raise ValueError('Invalid predictions')
    return s

def tune(f,t,e,cfg,seed,arms=GENOMIC):
    if min(np.bincount(e))<cfg.inner: raise ValueError('Insufficient inner events')
    rows=[]; best={a:None for a in ARMS[:2]}
    for j,(tr,va) in enumerate(StratifiedKFold(cfg.inner,shuffle=True,random_state=seed).split(t,e)):
        ft,fv=subset(f,tr),subset(f,va); ts,es=t[tr],e[tr]; pre_cache={}
        for a in arms:
            key=PRIMARY if a==ARMS[-1] else ('M1_pathway_ridge' if a=='M2_pathway_elastic' else a)
            if key not in pre_cache: pre_cache[key]=prepare(ft,ts,es,key,cfg,seed+100*j)
            rec,z=pre_cache[key]
            for lam in PENALTIES[a]:
                m=fit_prepared(a,rec,z,ts,es,lam,cfg,seed+100*j); s=predict(m,fv); met=v1.metrics(t[va],e[va],s)
                rows.append(dict(arm=a,inner_fold=j+1,penalty=lam,harrell_c=met['harrell_c'],ibs_1_3y=met['ibs_1_3y'],converged=m['solver'].get('converged')))
    df=pd.DataFrame(rows)
    for a in arms:
        agg=df[df.arm==a].groupby('penalty').harrell_c.agg(['mean','count']).reset_index(); agg=agg[agg['count']==cfg.inner]
        if agg.empty: raise ValueError('No supported inner tuning results: '+a)
        best[a]=float(agg.sort_values(['mean','penalty'],ascending=[False,False]).iloc[0].penalty)
    df['selected']=df.apply(lambda r:r.penalty==best[r.arm],axis=1)
    return best,df

def stress(xtrain,xtest,seed):
    rng=np.random.default_rng(seed); low=xtest.copy(); low[:,np.argsort(xtrain.mean(0),kind='stable')[:int(xtrain.shape[1]*.2)]]=np.nan
    return {'clean':xtest,'monotone_scale':xtest.astype(float)*3+2,'gene_specific_shift':xtest.astype(float)*rng.uniform(.6,1.6,xtest.shape[1])+rng.uniform(0,3,xtest.shape[1]),**{f'missing_{int(q*100)}pct':v1.masked(xtest,q,seed+271) for q in (.10,.20,.35)},'low_abundance_missing_20pct':low}

def diagnostics(t,e,s,baseline):
    m=v1.metrics(t,e,s); b=v1.metrics(t,e,baseline)['ibs_1_3y']; r=1-s[:,-1]; flat=v1.metrics(t,e,np.tile(s.mean(0),(len(t),1)))['ibs_1_3y']; ib=m['ibs_1_3y']
    return dict(**m,brier_skill_vs_KM=1-ib/b if b>0 else np.nan,ibs_mean_only=flat,individualization_ibs_gain=flat-ib,risk_sd=float(r.std()),risk_range=float(np.ptp(r)),risk_q05=float(np.quantile(r,.05)),risk_q95=float(np.quantile(r,.95)),near_constant_flag=bool(np.ptp(r)<.01),distinct_risk_1e6=len(np.unique(np.round(r,6))))

def stability(stack):
    r=1-np.asarray(stack)[:,:,-1]; pairs=[safe_rho(r[i],r[j]) for i in range(len(r)) for j in range(i)]
    return dict(mean_resample_rho=finite_mean(pairs),valid_resample_pairs=int(np.isfinite(pairs).sum()),total_resample_pairs=len(pairs),mean_resample_risk_sd=float(r.std(0).mean()))

def resampled_models(f,t,e,arm,lam,cfg,seed):
    return [fit_arm(subset(f,ix),t[ix],e[ix],arm,lam,cfg,seed+10000+j) for j in range(cfg.resamples) for ix in [rng_sample(e,seed+777+j)]]

def selected_rows(model,plan,**meta):
    name_cache={v:names_for(plan,v) for v in set(r['view'] for r in model['features'])}
    return [dict(**meta,arm=model['arm'],name=name_cache[r['view']][r['index']],**r) for r in model['features']]

def compare_folds(df):
    rows=[]
    for scenario,g in df.groupby('scenario'):
        for metric in ('harrell_c','ibs_1_3y','brier_skill_vs_KM'):
            pivot=g.pivot(index=['repeat','fold'],columns='arm',values=metric)
            for a in ARMS:
                if a==PRIMARY: continue
                z=(pivot[PRIMARY]-pivot[a]).dropna().to_numpy(); n=len(z); mean=finite_mean(z); ratio=float((g.n/g.n_train).mean()); se=float(z.std(ddof=1)*np.sqrt(1/n+ratio)) if n>1 else np.nan; q=student_t.ppf(.975,n-1) if n>1 else np.nan
                rows.append(dict(scenario=scenario,metric=metric,comparison=PRIMARY+'_minus_'+a,n_pairs=n,mean_difference=mean,approx_corrected_ci_low=mean-q*se,approx_corrected_ci_high=mean+q*se))
    return pd.DataFrame(rows)

def load_inputs(dev,gmt,universe):
    x,u,p,t,e,path,m=v1.dev_inputs(dev,gmt,universe)
    if min(np.bincount(e))<4: raise ValueError('Insufficient classes')
    return x,u,p,t,e,path,m

def cv(dev,gmt,universe,out,cfg):
    cfg.validate(); torch.set_num_threads(1); x,u,p,t,e,path,m=load_inputs(dev,gmt,universe); out=v1.fresh(out); plan=plan_features(u,path,cfg.seed); v1.json_write(out/'feature_plan.json',plan); f=features(x,plan)
    scores=[]; preds=[]; tune_rows=[]; selections=[]; solvers=[]; resample_rows=[]; oof=[]
    if min(np.bincount(e))<cfg.folds: raise ValueError('Insufficient outer events')
    for k,(tr,te) in enumerate(RepeatedStratifiedKFold(n_splits=cfg.folds,n_repeats=cfg.repeats,random_state=cfg.seed).split(t,e)):
        repeat,fold=divmod(k,cfg.folds); meta=dict(repeat=repeat+1,fold=fold+1); seed=cfg.seed+10000*k; ft=subset(f,tr); ttr,etr=t[tr],e[tr]; tt,et=t[te],e[te]
        best,inner=tune(ft,ttr,etr,cfg,seed); tune_rows.append(inner.assign(**meta)); stress_f={name:features(a,plan) for name,a in stress(x[tr],x[te],seed).items()}; base=np.tile(km(ttr,etr),(len(te),1))
        for arm in ARMS:
            # Same selection for M5/M6 because seed and training partition are identical.
            model=fit_arm(ft,ttr,etr,arm,best[arm],cfg,seed); selections.extend(selected_rows(model,plan,**meta)); solvers.append(dict(**meta,arm=arm,penalty=best[arm],stage='outer',**model['solver']))
            subs=resampled_models(ft,ttr,etr,arm,best[arm],cfg,seed) if arm in GENOMIC else []
            for j,sm in enumerate(subs): resample_rows.append(dict(**meta,arm=arm,resample=j+1,**sm['solver']))
            clean=predict(model,stress_f['clean']); r0=1-clean[:,-1]; stat=stability([predict(sm,stress_f['clean']) for sm in subs]) if subs else dict(mean_resample_rho=np.nan,valid_resample_pairs=0,total_resample_pairs=0,mean_resample_risk_sd=np.nan)
            for scenario,fx in stress_f.items():
                s=clean if scenario=='clean' else predict(model,fx); r=1-s[:,-1]; row=dict(**meta,arm=arm,scenario=scenario,n=len(te),n_train=len(tr),events=int(et.sum()),penalty=best[arm],**diagnostics(tt,et,s,base),**(stat if scenario=='clean' else {}),risk_rho_vs_clean=safe_rho(r,r0),mean_abs_risk_change=float(np.abs(r-r0).mean()))
                scores.append(row)
                for j,i in enumerate(te): preds.append(dict(**meta,arm=arm,scenario=scenario,patient_id=p[i],time_days=t[i],event=e[i],risk_3y=r[j],survival_1y=s[j,0],survival_2y=s[j,12],survival_3y=s[j,-1]))
                if scenario=='clean': oof.append((repeat+1,fold+1,arm,te.copy(),s.copy()))
            print(f'[cv] R{repeat+1} F{fold+1} {arm} C={scores[-7]["harrell_c"]:.4f} lambda={best[arm]}',flush=True)
        # Save intermediate snapshots for failure diagnosis; manifest only on success.
        pd.DataFrame(scores).to_csv(out/'fold_metrics.csv',index=False)
        pd.concat(tune_rows,ignore_index=True).to_csv(out/'inner_tuning.csv',index=False)
    df=pd.DataFrame(scores); cols=['harrell_c','mean_auc_1_2_3y','ibs_1_3y','brier_skill_vs_KM','risk_sd','risk_range','individualization_ibs_gain','mean_resample_rho','valid_resample_pairs','mean_resample_risk_sd','risk_rho_vs_clean','mean_abs_risk_change','near_constant_flag']
    summary=df.groupby(['arm','scenario'])[cols].agg(['mean','std','count']); summary.columns=['_'.join(a) for a in summary.columns]; summary.reset_index().to_csv(out/'cv_summary.csv',index=False)
    compare_folds(df).to_csv(out/'paired_differences.csv',index=False); pd.DataFrame(preds).to_csv(out/'oof_predictions.csv',index=False); pd.DataFrame(selections).to_csv(out/'selected_features.csv',index=False); pd.DataFrame(solvers).to_csv(out/'solver_diagnostics.csv',index=False); pd.DataFrame(resample_rows).to_csv(out/'resample_solver_diagnostics.csv',index=False)
    grid=np.full((cfg.repeats,len(ARMS),len(t),len(GRID)),np.nan)
    for rep,fold,arm,ix,s in oof: grid[rep-1,ARMS.index(arm),ix]=s
    if not np.isfinite(grid).all(): raise ValueError('Incomplete OOF grid')
    np.savez_compressed(out/'oof_clean_grid.npz',patient_ids=p,time_days=t,event=e,arms=np.array(ARMS),grid_days=GRID,survival=grid)
    pr=df[(df.arm==PRIMARY)&(df.scenario=='clean')]; v1.json_write(out/'targets.json',dict(targets=TARGETS,internal_mean_c=pr.harrell_c.mean(),internal_c_target_met=pr.harrell_c.mean()>=.58,internal_mean_resample_rho=pr.mean_resample_rho.mean(),internal_stability_target_met=pr.mean_resample_rho.notna().all() and (pr.valid_resample_pairs==pr.total_resample_pairs).all() and pr.mean_resample_rho.mean()>=.85,external_target='not evaluated; exploratory only'))
    v1.json_write(out/'manifest.json',dict(version=VERSION,completed=True,config=vars(cfg),primary=PRIMARY,arms=ARMS,targets=TARGETS,hashes=hashes(),universe_sha256=m['universe_sha256'],universe_manifest_sha256=v1.sha(Path(universe)/'manifest.json'),development_expression_sha256=m['development_expression_sha256'],development_clinical_sha256=v1.sha(Path(dev)/v1.DEV_CLINICAL),gmt_sha256=m['gmt_sha256'],feature_plan_sha256=v1.sha(out/'feature_plan.json'),result_hashes={p.name:v1.sha(p) for p in out.iterdir() if p.is_file()},patients=len(t),events=int(e.sum()),candidate_counts={v:len(names_for(plan,v)) for v in ('gene','pathway','pair','contrast')},numpy_version=np.__version__,torch_version=str(torch.__version__),external_values_used=False,external_outcomes_used_in_fit=False,AC_ICAM_prior_results_informed_design=True)); return out

def lock(dev,gmt,universe,cvdir,out):
    torch.set_num_threads(1); cvdir=Path(cvdir); cm=json.loads((cvdir/'manifest.json').read_text()); x,u,p,t,e,path,m=load_inputs(dev,gmt,universe)
    if not cm['completed'] or cm['version']!=VERSION or cm['hashes']!=hashes() or cm['universe_sha256']!=m['universe_sha256'] or cm['universe_manifest_sha256']!=v1.sha(Path(universe)/'manifest.json') or cm['development_clinical_sha256']!=v1.sha(Path(dev)/v1.DEV_CLINICAL) or cm['development_expression_sha256']!=m['development_expression_sha256'] or cm['gmt_sha256']!=m['gmt_sha256'] or cm['feature_plan_sha256']!=v1.sha(cvdir/'feature_plan.json'): raise ValueError('CV input/code integrity failure')
    for name,h in cm['result_hashes'].items():
        if v1.sha(cvdir/name)!=h: raise ValueError('CV result integrity failure: '+name)
    cfg=Config(**cm['config']); cfg.validate(); plan=json.loads((cvdir/'feature_plan.json').read_text()); out=v1.fresh(out); f=features(x,plan); best,inner=tune(f,t,e,cfg,cfg.seed+999999); inner.to_csv(out/'final_inner_tuning.csv',index=False)
    v1.json_write(out/'feature_plan.json',plan); u.to_csv(out/'universe.csv',index=False); v1.json_write(out/'development_ids.json',[hashlib.sha256(a.encode()).hexdigest() for a in p]); records=[]
    for a in ARMS:
        model=fit_arm(f,t,e,a,best[a],cfg,cfg.seed+999999); subs=resampled_models(f,t,e,a,best[a],cfg,cfg.seed+999999) if a in GENOMIC else []
        v1.json_write(out/(a+'.json'),dict(model=model,resamples=subs)); records.append(dict(arm=a,penalty=best[a],n_features=len(model['features']),**model['solver'])); print('[lock]',a,best[a],len(model['features']),flush=True)
    files={p.name:v1.sha(p) for p in out.iterdir() if p.is_file()}; v1.json_write(out/'model_manifest.json',dict(version=VERSION,locked=True,primary=PRIMARY,arms=ARMS,config=vars(cfg),default_protocol=cfg==Config(),hashes=hashes(),files=files,records=records,universe_source=m,cv_manifest_sha256=v1.sha(cvdir/'manifest.json'),patients=len(t),events=int(e.sum()),external_outcomes_used_in_fit=False,AC_ICAM_exploratory=True,confirmation_requires_untouched_cohort=True)); return out

def bootstrap(t,e,curves,reps):
    keys=('harrell_c','auc_1y','auc_2y','auc_3y','mean_auc_1_2_3y','ibs_1_3y','brier_skill_vs_KM'); rng=np.random.default_rng(2026)
    def calc(ix):
        met={a:v1.metrics(t[ix],e[ix],s[ix]) for a,s in curves.items()}; base=met[KM]['ibs_1_3y']
        for m in met.values(): m['brier_skill_vs_KM']=1-m['ibs_1_3y']/base if base>0 else np.nan
        for a in curves:
            if a!=PRIMARY: met[PRIMARY+'_minus_'+a]={k:met[PRIMARY][k]-met[a][k] for k in keys}
        return met
    point=calc(np.arange(len(t))); vals={a:{k:[] for k in keys} for a in point}
    for i in range(reps):
        m=calc(rng.integers(0,len(t),len(t)))
        for a in vals:
            for k in keys: vals[a][k].append(m[a][k])
    rows=[]
    for a,items in vals.items():
        for k,z in items.items():
            z=np.asarray(z); z=z[np.isfinite(z)]; ok=len(z)>=max(30,reps*.8); ci=np.quantile(z,[.025,.975]) if ok else [np.nan,np.nan]
            rows.append(dict(arm_or_difference=a,metric=k,estimate=point[a][k],bootstrap_requested=reps,bootstrap_valid=len(z),ci_low=ci[0],ci_high=ci[1]))
    return pd.DataFrame(rows)

def evaluate(modeldir,external,out,note,reps=1000):
    torch.set_num_threads(1); root=Path(modeldir); m=json.loads((root/'model_manifest.json').read_text()); external=Path(external)
    if not note.strip() or reps<30: raise ValueError('Need endpoint note and >=30 bootstraps')
    if m['version']!=VERSION or not m['locked'] or m['hashes']!=hashes(): raise ValueError('Locked code integrity failure')
    for name,h in m['files'].items():
        if v1.sha(root/name)!=h: raise ValueError('Locked file integrity failure: '+name)
    if v1.sha(external/v1.EXT_EXPRESSION)!=m['universe_source']['external_expression_sha256']: raise ValueError('External assay source changed')
    u=pd.read_csv(root/'universe.csv',dtype={'ensembl_id':str,'gene_symbol':str,'external_symbol':str}); plan=json.loads((root/'feature_plan.json').read_text()); x,p,t,e,excluded,labels=v1.read_external(external,u)
    if plan['gene_ids']!=u.ensembl_id.tolist(): raise ValueError('Gene order mismatch')
    dev=set(json.loads((root/'development_ids.json').read_text()))
    if any(hashlib.sha256(a.encode()).hexdigest() in dev for a in p): raise ValueError('Overlapping patient IDs')
    coverage=np.isfinite(x).all(0); pc=[coverage[ix].mean() for ix in plan['members']]
    if coverage.mean()<.95 or min(pc)<.5: raise ValueError('External coverage below gate')
    f=features(x,plan,False); curves={}; rows=[]; predictions=[]; calibration=[]; selection=[]
    bundles={a:json.loads((root/(a+'.json')).read_text()) for a in EXTERNAL}
    for a,b in bundles.items():
        for model in [b['model'],*b['resamples']]:
            avail=[np.isfinite(f[r['view']][:,r['index']]).mean() for r in model['features']]
            if avail and np.mean(avail)<.95: raise ValueError('Selected feature coverage below gate: '+a)
    out=v1.fresh(out); baseline=predict(bundles[KM]['model'],f)
    for a,b in bundles.items():
        model=b['model']; s=predict(model,f); curves[a]=s; stat=stability([predict(sm,f) for sm in b['resamples']]) if b['resamples'] else dict(mean_resample_rho=np.nan,valid_resample_pairs=0,total_resample_pairs=0,mean_resample_risk_sd=np.nan)
        observed=[np.isfinite(f[r['view']][:,r['index']]).mean() for r in model['features']]; rows.append(dict(arm=a,n=len(t),events=int(e.sum()),selected_feature_coverage=finite_mean(observed),**diagnostics(t,e,s,baseline),**stat))
        for r,q in zip(model['features'],observed): selection.append(dict(arm=a,view=r['view'],index=r['index'],coverage=q))
        for j in (0,12,24): calibration.append(dict(arm=a,horizon_days=GRID[j],mean_prediction=s[:,j].mean(),observed_km=v1.observed_survival(t,e,GRID[j]),sd_prediction=s[:,j].std()))
        for i in range(len(t)): predictions.append(dict(arm=a,patient_id=p[i],time_days=t[i],event=e[i],risk_3y=1-s[i,-1],survival_1y=s[i,0],survival_2y=s[i,12],survival_3y=s[i,-1]))
    pd.DataFrame(rows).to_csv(out/'external_metrics.csv',index=False); pd.DataFrame(predictions).to_csv(out/'external_predictions.csv',index=False); pd.DataFrame(calibration).to_csv(out/'external_calibration.csv',index=False); pd.DataFrame(selection).to_csv(out/'external_feature_coverage.csv',index=False); u.assign(observed=coverage).to_csv(out/'external_gene_coverage.csv',index=False); pd.DataFrame({'pathway':plan['pathways'],'coverage':pc}).to_csv(out/'external_pathway_coverage.csv',index=False); np.savez_compressed(out/'external_survival_grid.npz',patient_ids=p,grid_days=GRID,**curves)
    bootstrap(t,e,curves,reps).to_csv(out/'external_bootstrap.csv',index=False)
    pr=next(r for r in rows if r['arm']==PRIMARY); v1.json_write(out/'targets.json',dict(targets=TARGETS,external_brier_skill=pr['brier_skill_vs_KM'],external_skill_target_met=bool(pr['brier_skill_vs_KM']>=.02),external_mean_resample_rho=pr['mean_resample_rho'],external_stability_target_met=bool(pr['valid_resample_pairs']==pr['total_resample_pairs'] and pr['mean_resample_rho']>=.85),exploratory_only=True))
    v1.json_write(out/'manifest.json',dict(version=VERSION,completed=True,primary=PRIMARY,design='AC-ICAM exploratory; previous AC-ICAM outcomes informed v2 design',confirmation_requires_untouched_cohort=True,endpoint_note=note,endpoint_equivalence_verified_by_code=False,external_outcomes_used='evaluation only; no fitting or recalibration',n=len(t),events=int(e.sum()),excluded=excluded,universe_coverage=coverage.mean(),min_pathway_coverage=min(pc),patient_id_overlap=0,independence_note='Distinct IDs do not prove independence',locked_model_sha256=v1.sha(root/'model_manifest.json'),external_file_sha256={k:v1.sha(external/k) for k in (v1.EXT_EXPRESSION,v1.EXT_SAMPLE,v1.EXT_PATIENT)},bootstrap_reps=reps,omitted_arm=ARMS[2],omission_reason='incompatible abundance scale')); return out

def main():
    parser=argparse.ArgumentParser(description=__doc__); sub=parser.add_subparsers(dest='command',required=True)
    for cmd in ('cv','lock','evaluate'):
        p=sub.add_parser(cmd); p.add_argument('--out',required=True)
        if cmd!='evaluate':
            p.add_argument('--development-dir',default='data/processed'); p.add_argument('--gmt',default='data/pathways/ReactomePathways.gmt'); p.add_argument('--universe',default='results/pathway_transfer_v1/universe')
        if cmd=='cv':
            for k,v in vars(Config()).items(): p.add_argument('--'+k.replace('_','-'),type=int,default=v)
        if cmd=='lock': p.add_argument('--cv-dir',required=True)
        if cmd=='evaluate':
            p.add_argument('--model-dir',required=True); p.add_argument('--external-dir',default='data/external/_staging/cbioportal_datahub/public/coad_silu_2022'); p.add_argument('--os-origin-note',required=True); p.add_argument('--bootstrap-reps',type=int,default=1000)
    a=parser.parse_args()
    if a.command=='cv': cv(a.development_dir,a.gmt,a.universe,a.out,Config(**{k:getattr(a,k) for k in vars(Config())}))
    elif a.command=='lock': lock(a.development_dir,a.gmt,a.universe,a.cv_dir,a.out)
    else: evaluate(a.model_dir,a.external_dir,a.out,a.os_origin_note,a.bootstrap_reps)

if __name__=='__main__': main()
