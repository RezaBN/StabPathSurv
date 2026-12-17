"""StabPathSurv-Transfer v1: assay-adapted, outcome-held-out survival study.

Only assay gene labels are used to define the shared universe. No external
expression values or clinical files are accessed by CV/fit. Separate evaluate
subcommand consumes external outcomes after both rank models have been locked.
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.stats import rankdata, spearmanr
from sklearn.model_selection import RepeatedStratifiedKFold

from .features import FoldPreprocessor, load_gmt
from .losses import make_piecewise_targets, piecewise_exponential_nll, survival_from_piecewise
from .model import GraphSurvivalNet
from .train import seed_everything

VERSION = 1
EDGES = [0, 90, 180, 365.25, 730.5, 1095.75, 1461, 1826.25, 2556.75, 3652.5, 5000]
GRID = np.linspace(365.25, 1095.75, 25)
ARMS = ('abundance', 'rank', 'rank_masked')
PRIMARY = 'rank_masked'
DEV_EXPRESSION = 'coad_patient_expression.npz'
DEV_CLINICAL = 'coad_patient_clinical.csv'
EXT_EXPRESSION = 'data_mrna_seq_expression.txt'
EXT_SAMPLE = 'data_clinical_sample.txt'
EXT_PATIENT = 'data_clinical_patient.txt'


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def json_write(path, obj):
    def clean(x):
        if isinstance(x, dict): return {str(k): clean(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)): return [clean(v) for v in x]
        if isinstance(x, np.ndarray): return clean(x.tolist())
        if isinstance(x, np.generic): return clean(x.item())
        if isinstance(x, float) and not np.isfinite(x): return None
        return x
    path.write_text(json.dumps(clean(obj), indent=2, sort_keys=True, allow_nan=False) + '\n')


def fresh(path):
    path = Path(path)
    path.mkdir(parents=True, exist_ok=False)
    return path


def check_unique(values, name):
    if len(set(values)) != len(values) or any(not str(x).strip() for x in values):
        raise ValueError(f'Empty or duplicate {name}')


def valid_os(t, e):
    return np.isfinite(t) & (t > 0) & np.isin(e, [0, 1])


def load_dev(root):
    root = Path(root)
    with np.load(root / DEV_EXPRESSION, allow_pickle=False) as z:
        x = z['X'].astype(np.float32)
        ids, syms, patients = [z[k].astype(str) for k in ('gene_ids', 'gene_symbols', 'patient_ids')]
    c = pd.read_csv(root / DEV_CLINICAL, dtype={'patient_id': str})
    check_unique(ids, 'development gene IDs'); check_unique(patients, 'development patients')
    if x.shape != (len(patients), len(ids)) or len(syms) != len(ids):
        raise ValueError('Development shape mismatch')
    if not np.array_equal(c.patient_id.to_numpy(), patients):
        raise ValueError('Development clinical row order mismatch')
    if not np.isfinite(x).all() or (x < 0).any(): raise ValueError('Invalid development abundance')
    t = pd.to_numeric(c.time_days, errors='coerce').to_numpy(float)
    e = pd.to_numeric(c.event, errors='coerce').to_numpy(float)
    keep = valid_os(t, e)
    if not keep.any() or e[keep].sum() < 2: raise ValueError('Insufficient development events')
    return x[keep], ids, syms, patients[keep], t[keep], e[keep].astype(int)


def external_labels(path):
    # Strictly parse only gene annotation for universe construction.
    with open(path, newline='', encoding='utf-8-sig') as f:
        header = next(csv.reader(f, delimiter='\t'))
    if not header or header[0] != 'Hugo_Symbol': raise ValueError('Expected Hugo_Symbol first column')
    check_unique(header[1:], 'external expression sample IDs')
    genes = pd.read_csv(path, sep='\t', usecols=['Hugo_Symbol'], dtype=str, keep_default_na=False)
    return genes.Hugo_Symbol.str.strip().tolist()


def build_universe(dev_dir, gmt, external_dir, out, crosswalk=None):
    """Annotation-only restriction, no external numeric expression/outcome access."""
    dev_dir, gmt, external_dir = map(Path, (dev_dir, gmt, external_dir))
    with np.load(dev_dir / DEV_EXPRESSION, allow_pickle=False) as z:
        ids, syms = [z[k].astype(str) for k in ('gene_ids', 'gene_symbols')]
    check_unique(ids, 'development gene IDs')
    syms = [s.strip() for s in syms]
    dc = Counter(s.upper() for s in syms)
    ext_path = external_dir / EXT_EXPRESSION
    labels = external_labels(ext_path)
    ec = Counter(labels)
    ec_upper = Counter(s.upper() for s in labels)
    pathway_symbols = set().union(*load_gmt(gmt).values())
    aliases = {}
    if crosswalk:
        a = pd.read_csv(crosswalk, dtype=str, keep_default_na=False)
        needed = ['ensembl_id', 'external_symbol', 'evidence']
        if not set(needed).issubset(a): raise ValueError('Crosswalk needs ensembl_id, external_symbol, evidence')
        for key in needed: a[key] = a[key].str.strip()
        for key in needed[:2]: check_unique(a[key].tolist(), 'crosswalk '+key)
        if not set(a.ensembl_id).issubset(ids) or not a.evidence.str.strip().all():
            raise ValueError('Unknown development ID or missing crosswalk evidence')
        if not set(a.external_symbol).issubset(ec): raise ValueError('Unknown external symbol in crosswalk')
        aliases = {r.ensembl_id: (r.external_symbol, r.evidence) for r in a.itertuples()}
    rows = []
    for i, (gid, sym) in enumerate(zip(ids, syms)):
        target, evidence = aliases.get(gid, (sym, 'exact case-sensitive symbol match'))
        if not sym or dc[sym.upper()] != 1 or sym.upper() not in pathway_symbols: continue
        if not target or ec[target] != 1 or ec_upper[target.upper()] != 1: continue
        rows.append(dict(ensembl_id=gid, gene_symbol=sym, external_symbol=target, development_column=i,
                         mapping='curated' if gid in aliases else 'exact_symbol', evidence=evidence))
    # No many-to-one mapping: exclude ALL conflicting targets, not arbitrary winner.
    counts = Counter(r['external_symbol'] for r in rows)
    rows = [r for r in rows if counts[r['external_symbol']] == 1]
    rows.sort(key=lambda r:r['ensembl_id'])
    if len(rows) < 100: raise ValueError(f'Only {len(rows)} shared Reactome genes; inspect annotation')
    out = fresh(out)
    pd.DataFrame(rows).to_csv(out/'universe.csv', index=False)
    manifest = dict(version=VERSION, design='assay-adapted; outcome-held-out external evaluation',
        external_cohort='coad_silu_2022', n_universe=len(rows), external_label_count=len(labels),
        external_expression_sha256=sha(ext_path),
        external_label_sha256=hashlib.sha256('\n'.join(sorted(labels)).encode()).hexdigest(),
        development_expression_sha256=sha(dev_dir/DEV_EXPRESSION), gmt_sha256=sha(gmt),
        universe_sha256=sha(out/'universe.csv'), crosswalk_sha256=sha(crosswalk) if crosswalk else None,
        annotation_limit='Exact symbol identity is provisional; curated crosswalk requires verified historical annotation. No fuzzy mapping.',
        external_values_used=False, external_outcomes_used=False)
    json_write(out/'manifest.json',manifest)
    print(f'[universe] {len(rows)} shared Reactome genes; {sum(r["mapping"]=="curated" for r in rows)} curated mappings',flush=True)
    return out


def get_universe(root):
    root=Path(root); m=json.loads((root/'manifest.json').read_text())
    if m['version']!=VERSION or sha(root/'universe.csv')!=m['universe_sha256']:
        raise ValueError('Universe integrity failure')
    u=pd.read_csv(root/'universe.csv', dtype={'ensembl_id':str,'gene_symbol':str,'external_symbol':str})
    for k in ('ensembl_id','gene_symbol','external_symbol'): check_unique(u[k].tolist(), k)
    if len(u)!=m['n_universe']: raise ValueError('Universe size mismatch')
    return u,m


def rank_transform(x):
    """Midrank percentiles within each patient's observed universe; NaN = unavailable."""
    x=np.asarray(x,float)
    if x.ndim!=2 or np.isinf(x).any(): raise ValueError('Invalid rank inputs')
    out=np.full(x.shape,np.nan,dtype=np.float32)
    for i,row in enumerate(x):
        ok=np.isfinite(row); n=int(ok.sum())
        if not n: raise ValueError('No observed genes for patient')
        out[i,ok]=(rankdata(row[ok],method='average')-.5)/n
    return out


def representation(x, arm):
    if arm not in ARMS: raise ValueError('Unknown arm')
    return np.asarray(x,dtype=np.float32) if arm=='abundance' else rank_transform(x)


def fit_pre(x,t,e,u,pathways,arm,top_k=256,max_pathways=90):
    # Common abundance detectability gate, fitted only on the current training set.
    eligible=np.flatnonzero((x>1).mean(axis=0)>=.10)
    rep=representation(x,arm)
    sub=FoldPreprocessor.fit(rep[:,eligible],t,e,u.ensembl_id.to_numpy()[eligible],
        u.gene_symbol.to_numpy()[eligible],pathways,min_tpm=0,min_prevalence=.10,
        top_k_genes=top_k,max_pathways=max_pathways,pathway_min_overlap=3)
    d=sub.to_dict(); d['selected_indices']=eligible[sub.selected_indices].tolist()
    d['representation']='abundance' if arm=='abundance' else 'rank'
    return d


def pathway_features(rep, pre):
    x=rep[:,np.asarray(pre['selected_indices'],int)]
    z=(x-np.asarray(pre['gene_mean'],np.float32))/np.asarray(pre['gene_scale'],np.float32)
    # A missing assay row is not a zero abundance: standardized training mean.
    z=np.where(np.isnan(z),0.,z)
    if not np.isfinite(z).all(): raise ValueError('Nonfinite standardized feature')
    return np.clip(np.column_stack([z[:,ix].mean(axis=1) for ix in pre['pathway_gene_indices']]),-8,8).astype(np.float32)


def masked(x, fraction, seed):
    # Same mask for all patients mimics a missing assay panel.
    rng=np.random.default_rng(seed); ix=rng.permutation(x.shape[1])[:int(x.shape[1]*fraction)]
    a=x.copy(); a[:,ix]=np.nan; return a


def model_new(pre):
    return GraphSurvivalNet(len(pre['pathway_names']),0,len(EDGES)-1,pre['adjacency'],
        hidden_dim=32,dropout=.25,mode='pathway_mlp')


def train_seed(x,t,e,pre,arm,seed,epochs):
    seed_everything(seed)
    model=model_new(pre); opt=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.001)
    exposure, bins, events=make_piecewise_targets(t,e,EDGES)
    exposure,bins,events=map(torch.from_numpy,(exposure,bins,events))
    clean=torch.from_numpy(pathway_features(representation(x,arm),pre))
    empty=torch.empty((len(x),0)); best_loss=np.inf; best=None; best_epoch=0
    for ep in range(1,epochs+1):
        # Equal number of patient updates in all arms. Alternate clean and perturbed views.
        if arm=='rank_masked' and ep%2==0:
            frac=.10 if ep%4==2 else .20
            px=torch.from_numpy(pathway_features(rank_transform(masked(x,frac,seed+100003*ep)),pre))
        else: px=clean
        model.train()
        for ix in torch.randperm(len(t)).split(32):
            opt.zero_grad(set_to_none=True)
            raw,_,gates=model(px[ix],empty[ix])
            loss=piecewise_exponential_nll(raw,exposure[ix],bins[ix],events[ix])+.001*gates.mean()
            loss.backward(); torch.nn.utils.clip_grad_norm_(model.parameters(),5.); opt.step()
        model.eval()
        with torch.no_grad():
            raw,_,gates=model(clean,empty)
            loss=float(piecewise_exponential_nll(raw,exposure,bins,events)+.001*gates.mean())
        if not np.isfinite(loss): raise ValueError('Nonfinite training loss')
        if loss<best_loss-1e-4:
            best_loss=loss; best_epoch=ep; best=copy.deepcopy(model.state_dict())
    if best is None: raise ValueError('No trained checkpoint')
    model.load_state_dict(best); model.eval()
    return model,dict(seed=seed,epoch=best_epoch,clean_train_loss=best_loss)


def predict(model,px):
    model.eval()
    with torch.no_grad():
        raw,_,_=model(torch.from_numpy(px),torch.empty((len(px),0)))
        s=survival_from_piecewise(raw,EDGES,GRID)
    if not np.isfinite(s).all() or (np.diff(s,axis=1)>1e-8).any() or (s<0).any() or (s>1).any():
        raise ValueError('Invalid survival predictions')
    return s


def cindex(t,e,r):
    valid=(e[:,None]==1)&((t[:,None]<t[None,:])|((t[:,None]==t[None,:])&(e[None,:]==0)))
    delta=r[:,None]-r[None,:]
    return float((valid*((delta>1e-8)+.5*(np.abs(delta)<=1e-8))).sum()/valid.sum()) if valid.any() else np.nan


def censor_km(t,e):
    times,inv,n=np.unique(t,return_inverse=True,return_counts=True)
    d=np.bincount(inv,weights=1-e,minlength=len(times)); at=len(t)-np.r_[0,np.cumsum(n[:-1])]
    g=np.cumprod(1-d/at)
    return times,np.r_[1.,g]


def metrics(t,e,s):
    """Evaluation-cohort IPCW; no fitting or calibration of prediction model."""
    t,e,s=np.asarray(t,float),np.asarray(e,int),np.asarray(s,float)
    times,g=censor_km(t,e)
    left=g[np.searchsorted(times,t,side='left')]
    gh=g[np.searchsorted(times,GRID,side='right')]
    bs=[]; auc={}; out={'harrell_c':cindex(t,e,1-s[:,-1])}
    for j,h in enumerate(GRID):
        cases=(t<=h)&(e==1); controls=t>h
        # No extrapolation or denominator clipping; mark weak censoring support unavailable.
        supported=controls.any() and gh[j]>=.05 and (left[cases]>=.05).all()
        if supported:
            w=1/left[cases]; q=s[:,j]
            b=(np.sum(w*q[cases]**2)+np.sum((1-q[controls])**2)/gh[j])/len(t)
            if j in (0,12,24) and cases.any():
                delta=q[controls][None,:]-q[cases][:,None]
                auc[j]=float(np.sum(w[:,None]*((delta>1e-8)+.5*(np.abs(delta)<=1e-8)))/(w.sum()*controls.sum()))
        else: b=np.nan
        bs.append(b)
    for i,j in enumerate((0,12,24),1):
        out[f'auc_{i}y']=auc.get(j,np.nan); out[f'brier_{i}y']=bs[j]
        out[f'mean_survival_{i}y']=float(s[:,j].mean()); out[f'n_at_risk_after_{i}y']=int((t>GRID[j]).sum())
    out['mean_auc_1_2_3y']=float(np.mean([out[f'auc_{i}y'] for i in (1,2,3)]))
    out['ibs_1_3y']=float(np.sum((np.array(bs[:-1])+np.array(bs[1:]))/2)/24)
    out['ibs_3point']=float((bs[0]+2*bs[12]+bs[24])/4)
    return out


def observed_survival(t,e,h):
    times,inv,n=np.unique(t,return_inverse=True,return_counts=True)
    deaths=np.bincount(inv,weights=e,minlength=len(times))
    at=len(t)-np.r_[0,np.cumsum(n[:-1])]
    return float(np.prod((1-deaths/at)[times<=h])) if (t>=h).any() else np.nan


def seed_stats(stack):
    r=1-stack[:,:,-1]; correlations=[]
    for i in range(len(r)):
        for j in range(i):
            if np.std(r[i])>0 and np.std(r[j])>0: correlations.append(float(spearmanr(r[i],r[j]).statistic))
    return dict(mean_seed_rho=float(np.mean(correlations)) if correlations else np.nan,
                mean_seed_risk_sd=float(r.std(axis=0).mean()))


def dev_inputs(dev,gmt,universe):
    u,m=get_universe(universe); dev,gmt=Path(dev),Path(gmt)
    if sha(dev/DEV_EXPRESSION)!=m['development_expression_sha256'] or sha(gmt)!=m['gmt_sha256']:
        raise ValueError('Development expression or Reactome GMT differs from universe manifest')
    x,ids,syms,p,t,e=load_dev(dev)
    ix=u.development_column.to_numpy(int)
    if not np.array_equal(ids[ix],u.ensembl_id) or not np.array_equal(syms[ix],u.gene_symbol):
        raise ValueError('Universe index alignment failure')
    return x[:,ix],u,p,t,e,load_gmt(gmt),m


def dependency_hashes():
    return {name:sha(Path(__file__).with_name(name+'.py')) for name in ('model','features','losses','train')}


def run_cv(dev,gmt,universe,out,folds=5,repeats=2,seeds=5,epochs=10,seed=2026):
    x,u,p,t,e,pathways,m=dev_inputs(dev,gmt,universe)
    out=fresh(out); scores=[]; preds=[]; seed_rows=[]; pathway_rows=[]; gene_rows=[]; seed_eval=[]
    if min(np.bincount(e))<folds: raise ValueError('Too few observations for stratified folds')
    cv=RepeatedStratifiedKFold(n_splits=folds,n_repeats=repeats,random_state=seed)
    for k,(tr,te) in enumerate(cv.split(x,e)):
        repeat,fold=divmod(k,folds); fseed=seed+10000*k
        # Same synthetic shifts across all arms; independent of held-out outcomes.
        srng=np.random.default_rng(fseed+877)
        low=x[te].copy(); low[:,np.argsort(x[tr].mean(axis=0),kind='stable')[:int(x.shape[1]*.20)]]=np.nan
        stress={'clean':x[te], 'monotone_scale':3.*x[te].astype(float)+2.,
                'gene_specific_shift':x[te].astype(float)*srng.uniform(.6,1.6,x.shape[1])+srng.uniform(0,3,x.shape[1]),
                **{f'missing_{int(f*100)}pct':masked(x[te],f,fseed+271) for f in (.10,.20,.35)},
                'low_abundance_missing_20pct':low}
        # Rank and masked rank share exactly the same selected genes and pathways.
        pre_rank=fit_pre(x[tr],t[tr],e[tr],u,pathways,'rank')
        for arm in ARMS:
            pre=fit_pre(x[tr],t[tr],e[tr],u,pathways,arm) if arm=='abundance' else pre_rank
            for gid,sym,z in zip(pre['gene_ids'],pre['gene_symbols'],pre['screening_z']):
                gene_rows.append(dict(repeat=repeat+1,fold=fold+1,arm=arm,ensembl_id=gid,gene_symbol=sym,cox_score_z=z))
            for name in pre['pathway_names']: pathway_rows.append(dict(repeat=repeat+1,fold=fold+1,arm=arm,pathway=name))
            models=[]
            for i in range(seeds):
                model,rec=train_seed(x[tr],t[tr],e[tr],pre,arm,fseed+1000*i,epochs)
                models.append(model); seed_rows.append(dict(repeat=repeat+1,fold=fold+1,arm=arm,**rec))
            clean=None
            for scenario,a in stress.items():
                px=pathway_features(representation(a,arm),pre)
                stack=np.stack([predict(model,px) for model in models]); s=stack.mean(axis=0)
                if clean is None:
                    clean=s.copy()
                    for i,ss in enumerate(stack):
                        seed_eval.append(dict(repeat=repeat+1,fold=fold+1,arm=arm,seed=fseed+1000*i,**metrics(t[te],e[te],ss)))
                r=1-s[:,-1]; r0=1-clean[:,-1]
                row=dict(repeat=repeat+1,fold=fold+1,arm=arm,scenario=scenario,n=len(te),events=int(e[te].sum()),
                    **metrics(t[te],e[te],s),**seed_stats(stack),
                    observed_universe_fraction=float(np.isfinite(a).mean()),
                    observed_selected_fraction=float(np.isfinite(a[:,pre['selected_indices']]).mean()),
                    mean_abs_risk_change=float(np.abs(r-r0).mean()),
                    risk_rho_vs_clean=float(spearmanr(r,r0).statistic) if np.std(r)>0 and np.std(r0)>0 else np.nan)
                scores.append(row)
                for j,idx in enumerate(te): preds.append(dict(repeat=repeat+1,fold=fold+1,arm=arm,scenario=scenario,
                    patient_id=p[idx],time_days=t[idx],event=e[idx],risk_3y=r[j],survival_1y=s[j,0],survival_2y=s[j,12],survival_3y=s[j,24]))
            print(f'[cv] R{repeat+1} F{fold+1} {arm}: C={scores[-len(stress)]["harrell_c"]:.4f}',flush=True)
    df=pd.DataFrame(scores); df.to_csv(out/'fold_metrics.csv',index=False)
    pd.DataFrame(preds).to_csv(out/'oof_predictions.csv',index=False)
    pd.DataFrame(seed_rows).to_csv(out/'seed_training.csv',index=False)
    pd.DataFrame(pathway_rows).to_csv(out/'fold_pathways.csv',index=False)
    pd.DataFrame(gene_rows).to_csv(out/'fold_selected_genes.csv',index=False)
    pd.DataFrame(seed_eval).to_csv(out/'fold_seed_metrics.csv',index=False)
    cols=['harrell_c','mean_auc_1_2_3y','ibs_1_3y','ibs_3point','mean_seed_rho','mean_seed_risk_sd','mean_abs_risk_change','risk_rho_vs_clean']
    summary=df.groupby(['arm','scenario'])[cols].agg(['mean','std','count'])
    summary.columns=['_'.join(v) for v in summary.columns]
    summary.reset_index().to_csv(out/'cv_summary.csv',index=False)
    pivot=df.pivot(index=['repeat','fold','scenario'],columns='arm',values='harrell_c')
    pivot['rank_minus_abundance']=pivot['rank']-pivot['abundance']; pivot['masked_minus_rank']=pivot['rank_masked']-pivot['rank']
    pivot.to_csv(out/'paired_cindex_differences.csv')
    json_write(out/'manifest.json',dict(version=VERSION,folds=folds,repeats=repeats,seeds=seeds,epochs=epochs,seed=seed,
        universe_sha256=m['universe_sha256'],universe_manifest_sha256=sha(Path(universe)/'manifest.json'),primary=PRIMARY,development_patients=len(p),development_events=int(e.sum()),
        development_clinical_sha256=sha(Path(dev)/DEV_CLINICAL),source_sha256=sha(__file__),dependency_hashes=dependency_hashes(),external_outcomes_used=False,
        completed=True,default_protocol=(folds,repeats,seeds,epochs,seed)==(5,2,5,10,2026)))
    return out


def fit_locked(dev,gmt,universe,out,cv_dir):
    x,u,p,t,e,pathways,m=dev_inputs(dev,gmt,universe)
    cvm=json.loads((Path(cv_dir)/'manifest.json').read_text())
    if not cvm.get('completed') or not cvm.get('default_protocol') or cvm['universe_sha256']!=m['universe_sha256'] or cvm['universe_manifest_sha256']!=sha(Path(universe)/'manifest.json') or cvm['source_sha256']!=sha(__file__) or cvm.get('dependency_hashes')!=dependency_hashes() or cvm['development_clinical_sha256']!=sha(Path(dev)/DEV_CLINICAL):
        raise ValueError('Completed default CV with matching data and source required before locking')
    out=fresh(out); u.to_csv(out/'universe.csv',index=False)
    # Bundle itself contains only training provenance, preprocessor and frozen model files.
    json_write(out/'development_ids.json',[hashlib.sha256(v.encode()).hexdigest() for v in p])
    pre=fit_pre(x,t,e,u,pathways,'rank'); json_write(out/'rank_preprocessor.json',pre)
    records=[]
    for arm in ('rank','rank_masked'):
        for i in range(5):
            model,rec=train_seed(x,t,e,pre,arm,2026+1000*i,10)
            name=f'{arm}_seed_{i:02d}.pt'; torch.save(model.state_dict(),out/name)
            records.append(dict(arm=arm,file=name,**rec)); print(f'[lock] {arm} seed {i} epoch {rec["epoch"]}',flush=True)
    files={p.name:sha(p) for p in out.iterdir() if p.is_file()}
    json_write(out/'model_manifest.json',dict(version=VERSION,locked=True,primary=PRIMARY,secondary='rank',
        source_sha256=sha(__file__), architecture_sha256=sha(Path(__file__).with_name('model.py')),
        features_sha256=sha(Path(__file__).with_name('features.py')),losses_sha256=sha(Path(__file__).with_name('losses.py')),
        train_sha256=sha(Path(__file__).with_name('train.py')),files=files,records=records,universe_source=m,
        cv_manifest_sha256=sha(Path(cv_dir)/'manifest.json'),development_clinical_sha256=sha(Path(dev)/DEV_CLINICAL),
        n_development=len(p),events=int(e.sum()),n_selected=len(pre['selected_indices']),n_pathways=len(pre['pathway_names']),
        edges=EDGES,grid=GRID,external_outcomes_used=False,torch_version=torch.__version__,numpy_version=np.__version__))
    return out


def read_external(root,u):
    root=Path(root); path=root/EXT_EXPRESSION
    labels=external_labels(path); counts=Counter(labels)
    header=pd.read_csv(path,sep='\t',nrows=0).columns.tolist(); sample_ids=header[1:]
    selected=set(u.external_symbol)
    # Read full numeric matrix only at external evaluation stage; reject nonfinite/negative source measurements.
    ext=pd.read_csv(path,sep='\t',keep_default_na=False)
    ext['Hugo_Symbol']=ext.Hugo_Symbol.astype(str).str.strip()
    ext=ext[ext.Hugo_Symbol.isin(selected)&ext.Hugo_Symbol.map(counts).eq(1)].set_index('Hugo_Symbol')
    arr=ext.apply(pd.to_numeric,errors='coerce').to_numpy(float)
    if not np.isfinite(arr).all() or (arr<0).any(): raise ValueError('Invalid matched expression values')
    frame=pd.DataFrame(arr,index=ext.index,columns=sample_ids)
    x=frame.reindex(u.external_symbol).to_numpy(float).T
    samples=pd.read_csv(root/EXT_SAMPLE,sep='\t',comment='#',dtype=str,keep_default_na=False)
    patients=pd.read_csv(root/EXT_PATIENT,sep='\t',comment='#',dtype=str,keep_default_na=False)
    for key in ('SAMPLE_ID','PATIENT_ID'): check_unique(samples[key].tolist(), 'external sample table '+key)
    check_unique(patients.PATIENT_ID.tolist(),'external patient table')
    if set(samples.SAMPLE_ID)!=set(sample_ids): raise ValueError('External sample ID mismatch')
    samples=samples.set_index('SAMPLE_ID').loc[sample_ids]
    if not samples.SAMPLE_TYPE.str.lower().str.contains('primary',regex=False).all(): raise ValueError('Non-primary samples present; review cohort')
    p=samples.PATIENT_ID.to_numpy(str)
    if not set(p).issubset(set(patients.PATIENT_ID)): raise ValueError('External missing patient metadata')
    patients=patients.set_index('PATIENT_ID').loc[p]
    t=pd.to_numeric(patients.OS_MONTHS,errors='coerce').to_numpy(float)*365.25/12
    e=patients.OS_STATUS.map({'0:LIVING':0,'1:DECEASED':1}).to_numpy(float)
    keep=valid_os(t,e)
    if not keep.any(): raise ValueError('No evaluable external outcomes')
    return x[keep],p[keep],t[keep],e[keep].astype(int),int((~keep).sum()),labels


def bootstrap(t,e,stacks,reps=1000):
    keys=['harrell_c','auc_1y','auc_2y','auc_3y','mean_auc_1_2_3y','ibs_1_3y']
    point={a:metrics(t,e,s) for a,s in stacks.items()}
    vals={a:{k:[] for k in keys} for a in (*stacks,'rank_masked_minus_rank')}
    rng=np.random.default_rng(2026)
    for _ in range(reps):
        ix=rng.integers(0,len(t),len(t)); m={a:metrics(t[ix],e[ix],s[ix]) for a,s in stacks.items()}
        for k in keys:
            for a in stacks: vals[a][k].append(m[a][k])
            vals['rank_masked_minus_rank'][k].append(m['rank_masked'][k]-m['rank'][k])
    rows=[]
    for a,v in vals.items():
        for k,z in v.items():
            z=np.asarray(z); z=z[np.isfinite(z)]; ok=len(z)>=max(30,reps*.8)
            est=point[a][k] if a in point else point['rank_masked'][k]-point['rank'][k]
            rows.append(dict(arm=a,metric=k,estimate=est,bootstrap_requested=reps,bootstrap_valid=len(z),
                ci_low=np.quantile(z,.025) if ok else np.nan,ci_high=np.quantile(z,.975) if ok else np.nan))
    return pd.DataFrame(rows)


def evaluate(model_dir,external_dir,out,os_origin,bootstrap_reps=1000,os_origin_status='unverified'):
    root=Path(model_dir); m=json.loads((root/'model_manifest.json').read_text())
    if m['version']!=VERSION or not m['locked'] or m['source_sha256']!=sha(__file__): raise ValueError('Model source/version mismatch')
    for name in ('model','features','losses','train'):
        if m[('architecture' if name=='model' else name)+'_sha256']!=sha(Path(__file__).with_name(name+'.py')): raise ValueError('Dependency source differs from lock: '+name)
    for name,digest in m['files'].items():
        if sha(root/name)!=digest: raise ValueError('Frozen bundle hash mismatch: '+name)
    if not os_origin.strip() or os_origin_status not in {'verified','unverified'}: raise ValueError('Document OS time origin/comparability; use explicit unverified sensitivity label if necessary')
    u=pd.read_csv(root/'universe.csv',dtype=str); pre=json.loads((root/'rank_preprocessor.json').read_text())
    if sha(Path(external_dir)/EXT_EXPRESSION)!=m['universe_source']['external_expression_sha256']:
        raise ValueError('External expression source changed after universe freeze')
    x,p,t,e,excluded,labels=read_external(external_dir,u)
    dh=set(json.loads((root/'development_ids.json').read_text()))
    if any(hashlib.sha256(v.encode()).hexdigest() in dh for v in p): raise ValueError('Development/external patient ID overlap')
    # Label fingerprint fixes the intended assay; changed panels require a new protocol.
    label_sha=hashlib.sha256('\n'.join(sorted(labels)).encode()).hexdigest()
    if label_sha!=m['universe_source']['external_label_sha256']: raise ValueError('External annotation labels changed after universe freeze')
    observed=np.isfinite(x).all(axis=0); sel=observed[np.asarray(pre['selected_indices'],int)]
    pc=np.array([sel[ix].mean() for ix in pre['pathway_gene_indices']])
    if observed.mean()<.95 or sel.mean()<.95 or pc.min()<.50: raise ValueError('External gene/pathway coverage below frozen gate')
    px=pathway_features(rank_transform(x),pre)
    out=fresh(out); results=[]; pred=[]; ensembles={}; seed_rows=[]
    for arm in ('rank','rank_masked'):
        recs=[r for r in m['records'] if r['arm']==arm]
        if len(recs)!=5: raise ValueError('Expected five seeds per arm')
        ss=[]
        for rec in recs:
            model=model_new(pre); model.load_state_dict(torch.load(root/rec['file'],map_location='cpu',weights_only=True))
            s=predict(model,px); ss.append(s)
            seed_rows.append(dict(arm=arm,seed=rec['seed'],**metrics(t,e,s)))
        stack=np.stack(ss); s=stack.mean(axis=0); ensembles[arm]=s
        results.append(dict(arm=arm,os_origin_status=os_origin_status,n=len(t),events=int(e.sum()),**metrics(t,e,s),**seed_stats(stack)))
        for j in range(len(t)):
            pred.append(dict(arm=arm,patient_id=p[j],time_days=t[j],event=e[j],risk_3y=1-s[j,-1],
                survival_1y=s[j,0],survival_2y=s[j,12],survival_3y=s[j,24],risk_sd=stack[:,j,-1].std()))
    pd.DataFrame(results).to_csv(out/'external_metrics.csv',index=False)
    cal=[]
    for arm,s in ensembles.items():
        for j in (0,12,24):
            obs=observed_survival(t,e,GRID[j]); predmean=float(s[:,j].mean())
            cal.append(dict(arm=arm,horizon_days=GRID[j],mean_prediction=predmean,
                            observed_km=obs,pred_minus_observed=predmean-obs,n_followup_at_least_horizon=int((t>=GRID[j]).sum())))
    pd.DataFrame(cal).to_csv(out/'external_calibration.csv',index=False)
    rr=rank_transform(x)[:,np.asarray(pre['selected_indices'],int)]
    mu=np.asarray(pre['gene_mean']); sd=np.asarray(pre['gene_scale']); z=(rr-mu)/sd
    pd.DataFrame(dict(ensembl_id=pre['gene_ids'],gene_symbol=pre['gene_symbols'],
        training_rank_mean=mu,training_rank_sd=sd,external_rank_mean=np.nanmean(rr,axis=0),
        external_rank_sd=np.nanstd(rr,axis=0),fraction_abs_z_gt5=np.nanmean(np.where(np.isnan(z),np.nan,np.abs(z)>5),axis=0))).to_csv(out/'external_rank_shift.csv',index=False)
    pd.DataFrame(pred).to_csv(out/'external_predictions.csv',index=False)
    pd.DataFrame(seed_rows).to_csv(out/'external_seed_metrics.csv',index=False)
    np.savez_compressed(out/'external_survival_grid.npz',patient_ids=p,grid_days=GRID,**ensembles)
    pd.DataFrame({'pathway':pre['pathway_names'],'coverage':pc}).to_csv(out/'external_pathway_coverage.csv',index=False)
    u.assign(observed=observed).to_csv(out/'external_gene_coverage.csv',index=False)
    bootstrap(t,e,ensembles,bootstrap_reps).to_csv(out/'external_bootstrap.csv',index=False)
    json_write(out/'manifest.json',dict(version=VERSION,design='assay-adapted outcome-held-out external evaluation',
        primary=PRIMARY,locked_model_sha256=sha(root/'model_manifest.json'),external_file_sha256={k:sha(Path(external_dir)/k) for k in (EXT_EXPRESSION,EXT_SAMPLE,EXT_PATIENT)},
        os_origin_note=os_origin,os_origin_status_user_declared=os_origin_status,os_origin_verified_by_code=False,
        evaluation_label='endpoint-origin sensitivity only' if os_origin_status=='unverified' else 'assay-adapted outcome-held-out evaluation',n=len(t),events=int(e.sum()),excluded=excluded,
        universe_coverage=observed.mean(),selected_coverage=sel.mean(),min_pathway_coverage=pc.min(),
        patient_id_overlap=0,independence_note='Distinct patient identifiers do not alone establish cohort independence',
        external_outcomes_used='evaluation only, including evaluation-cohort censoring weights; no recalibration',
        no_abundance_external_comparison='incompatible measurement scale',bootstrap_reps=bootstrap_reps,completed=True))
    print(pd.DataFrame(results).to_string(index=False),flush=True); return out


def main():
    p=argparse.ArgumentParser(description=__doc__); sub=p.add_subparsers(dest='command',required=True)
    for cmd in ('universe','cv','fit','evaluate'):
        a=sub.add_parser(cmd); a.add_argument('--out',required=True)
        if cmd!='evaluate': a.add_argument('--development-dir',default='data/processed'); a.add_argument('--gmt',default='data/pathways/ReactomePathways.gmt')
        if cmd in ('universe','evaluate'): a.add_argument('--external-dir',default='data/external/_staging/cbioportal_datahub/public/coad_silu_2022')
        if cmd=='universe': a.add_argument('--crosswalk')
        if cmd in ('cv','fit'): a.add_argument('--universe',required=True)
        if cmd=='cv':
            for key,default in [('folds',5),('repeats',2),('seeds',5),('epochs',10),('seed',2026)]: a.add_argument('--'+key,type=int,default=default)
        if cmd=='fit': a.add_argument('--cv-dir',required=True)
        if cmd=='evaluate': a.add_argument('--model-dir',required=True); a.add_argument('--os-origin-note',required=True); a.add_argument('--bootstrap-reps',type=int,default=1000); a.add_argument('--os-origin-status',choices=['verified','unverified'],default='unverified')
    a=p.parse_args(); torch.set_num_threads(1)
    if a.command=='universe': build_universe(a.development_dir,a.gmt,a.external_dir,a.out,a.crosswalk)
    elif a.command=='cv':
        if min(a.folds-1,a.repeats,a.seeds,a.epochs)<1: p.error('Positive folds/repeats/seeds/epochs required; folds >=2')
        run_cv(a.development_dir,a.gmt,a.universe,a.out,a.folds,a.repeats,a.seeds,a.epochs,a.seed)
    elif a.command=='fit': fit_locked(a.development_dir,a.gmt,a.universe,a.out,a.cv_dir)
    elif a.command=='evaluate':
        if a.bootstrap_reps<30: p.error('At least 30 bootstrap repetitions required')
        evaluate(a.model_dir,a.external_dir,a.out,a.os_origin_note,a.bootstrap_reps,a.os_origin_status)

if __name__=='__main__': main()
