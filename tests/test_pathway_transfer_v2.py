import json
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from scipy.optimize import check_grad
import torch
from stabpath_surv import pathway_transfer as v1
from stabpath_surv import pathway_transfer_v2 as v2

@pytest.fixture
def dataset(tmp_path):
    rng=np.random.default_rng(42); n=48; genes=160
    dev=tmp_path/'dev'; ext=tmp_path/'ext'; dev.mkdir(); ext.mkdir()
    ids=np.array([f'ENSG{i:011d}' for i in range(genes)]); syms=np.array([f'G{i:03}' for i in range(genes)])
    p=np.array([f'DEV{i:03}' for i in range(n)]); x=rng.uniform(0,8,(n,genes)).astype(np.float32)
    t=np.linspace(60,2200,n); e=np.tile([0,1],n//2)
    np.savez_compressed(dev/v1.DEV_EXPRESSION,X=x,gene_ids=ids,gene_symbols=syms,patient_ids=p)
    pd.DataFrame(dict(patient_id=p,time_days=t,event=e)).to_csv(dev/v1.DEV_CLINICAL,index=False)
    gmt=tmp_path/'pathways.gmt'; gmt.write_text('\n'.join('\t'.join([f'P{i}',f'R-HSA-{i}',*syms[i:i+35]]) for i in range(0,125,10)))
    samples=[f'EXT{i:03}-S' for i in range(n)]; patients=[f'EXT{i:03}' for i in range(n)]
    em=pd.DataFrame((x.astype(float)*3+2).T,columns=samples); em.insert(0,'Hugo_Symbol',syms)
    em.iloc[::-1].to_csv(ext/v1.EXT_EXPRESSION,sep='\t',index=False)
    pd.DataFrame(dict(SAMPLE_ID=samples,PATIENT_ID=patients,SAMPLE_TYPE='Primary')).iloc[::-1].to_csv(ext/v1.EXT_SAMPLE,sep='\t',index=False)
    pd.DataFrame(dict(PATIENT_ID=patients,OS_MONTHS=t*12/365.25,OS_STATUS=np.where(e==1,'1:DECEASED','0:LIVING'))).iloc[::-1].to_csv(ext/v1.EXT_PATIENT,sep='\t',index=False)
    u=v1.build_universe(dev,gmt,ext,tmp_path/'v1_universe')
    return dev,ext,gmt,u,tmp_path

def test_cox_gradient_ties_and_direction():
    x=np.array([[3.,0.],[2.,1.],[1.,2.],[0.,3.],[0.,2.]])
    t=np.array([1.,2.,2.,4.,5.]); e=np.array([1,1,1,0,1]); obj=v2.cox_objective(x,t,e)
    assert check_grad(lambda b:obj(b)[0],lambda b:obj(b)[1],np.array([.1,-.2]))<1e-6
    b,info=v2.fit_cox(x,t,e,.1); assert b[0]>0 and info['converged']
    b,info=v2.fit_cox(x,t,e,100.,True); assert np.allclose(b,0.) and info['converged']

def test_baselines_and_metrics():
    t=np.array([100.,2000.]); e=np.array([1,1]); s=v2.km(t,e)
    np.testing.assert_array_equal(s,.5*np.ones(25)); p=v2.piecewise(t,e); assert np.all(np.diff(p)<=0)
    base=np.tile(s,(2,1)); d=v2.diagnostics(t,e,base,base)
    assert d['harrell_c']==.5 and d['brier_skill_vs_KM']==0 and d['near_constant_flag'] and d['individualization_ibs_gain']==0
    assert np.isnan(v2.stability([base,base])['mean_resample_rho'])

def test_invariance_missing_and_locality(dataset):
    dev,ext,gmt,u,_=dataset; x,uni,p,t,e,path,m=v2.load_inputs(dev,gmt,u); plan=v2.plan_features(uni,path)
    a=v2.features(x,plan); b=v2.features(x.astype(float)*7+4,plan); c=v2.features(x[:1],plan)
    for k in ('gene','pathway','pair','contrast'):
        np.testing.assert_array_equal(a[k],b[k]); np.testing.assert_array_equal(a[k][:1],c[k])
    xx=x.copy(); xx[:,plan['members'][0]]=np.nan; f=v2.features(xx,plan)
    assert np.isnan(f['pathway'][:,0]).all()
    rec=[dict(view='pathway',index=0,mean=.3,scale=.2)]; assert np.all(v2.transform(f,rec)==0.)
    # Tie encoding and missing pair are distinct.
    xx=x.copy(); i,j=plan['pairs'][0]; xx[0,j]=xx[0,i]; xx[1,j]=np.nan
    f=v2.features(xx,plan); assert f['pair'][0,0]==.5 and np.isnan(f['pair'][1,0])

def test_selection_train_only_and_reproducibility(dataset):
    dev,ext,gmt,u,_=dataset; x,uni,p,t,e,path,m=v2.load_inputs(dev,gmt,u); plan=v2.plan_features(uni,path); cfg=v2.Config(stability_draws=3)
    tr=np.arange(32); te=np.arange(32,len(x)); f=v2.features(x,plan); m1=v2.fit_arm(v2.subset(f,tr),t[tr],e[tr],v2.PRIMARY,1.,cfg,123)
    y=x.copy(); y[te]=y[te]*10+3; tt=t.copy(); tt[te]=tt[te][::-1]; ee=e.copy(); ee[te]=1-ee[te]; f2=v2.features(y,plan); m2=v2.fit_arm(v2.subset(f2,tr),tt[tr],ee[tr],v2.PRIMARY,1.,cfg,123)
    assert m1['features']==m2['features']; np.testing.assert_array_equal(m1['beta'],m2['beta']); np.testing.assert_array_equal(m1['baseline'],m2['baseline'])
    assert set(r['view'] for r in m1['features'])=={'pathway','pair','contrast'}

def test_full_cv_lock_external(dataset):
    torch.set_num_threads(1); dev,ext,gmt,u,root=dataset; old={p.name:v1.sha(p) for p in u.iterdir()}
    for name in (v1.EXT_SAMPLE,v1.EXT_PATIENT): (ext/name).rename(ext/(name+'.hidden'))
    cfg=v2.Config(folds=5,repeats=2,inner=3,stability_draws=3,resamples=2,mlp_epochs=5)
    cv=v2.cv(dev,gmt,u,root/'cv',cfg); d=pd.read_csv(cv/'fold_metrics.csv'); assert len(d)==700
    assert set(d.arm)==set(v2.ARMS); assert len(pd.read_csv(cv/'inner_tuning.csv'))==10*3*8*3
    assert (d[d.arm==v2.KM].harrell_c==.5).all()
    assert (d[(d.arm.isin(v2.EXTERNAL))&(d.scenario=='monotone_scale')].mean_abs_risk_change<1e-12).all()
    with np.load(cv/'oof_clean_grid.npz') as z: assert z['survival'].shape==(2,10,48,25) and np.isfinite(z['survival']).all()
    assert not json.loads((cv/'manifest.json').read_text())['external_outcomes_used_in_fit']
    model=v2.lock(dev,gmt,u,cv,root/'model'); assert all((model/(a+'.json')).exists() for a in v2.ARMS)
    assert {p.name:v1.sha(p) for p in u.iterdir()}==old
    for name in (v1.EXT_SAMPLE,v1.EXT_PATIENT): (ext/(name+'.hidden')).rename(ext/name)
    ev=v2.evaluate(model,ext,root/'eval','synthetic',30); m=json.loads((ev/'manifest.json').read_text()); assert m['completed'] and m['n']==48 and m['confirmation_requires_untouched_cohort']
    assert len(pd.read_csv(ev/'external_metrics.csv'))==9; assert len(pd.read_csv(ev/'external_bootstrap.csv'))==17*7
    with pytest.raises(FileExistsError): v2.evaluate(model,ext,ev,'synthetic',30)
    with open(model/(v2.PRIMARY+'.json'),'a') as f: f.write('\n')
    with pytest.raises(ValueError,match='integrity'): v2.evaluate(model,ext,root/'bad','synthetic',30)
