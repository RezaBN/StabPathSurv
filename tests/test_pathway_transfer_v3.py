import json
import numpy as np
import pandas as pd
import pytest
from stabpath_surv import pathway_transfer as v1, pathway_transfer_v2 as v2, pathway_transfer_v3 as v3
from test_pathway_transfer_v2 import dataset


def test_calibration_choice_and_support():
    rows=[dict(value=l,harrell_c=c,ibs_1_3y=b) for l,c,b in [(1,.60,.19),(10,.595,.14),(100,.58,.13)] for _ in range(3)]
    assert v3.choose(rows,'value',3)==10
    assert v3.choose(rows,'value',3,True)==1
    rows[3]['ibs_1_3y']=np.nan
    assert v3.choose(rows,'value',3)==1
    with pytest.raises(ValueError): v3.choose(rows,'value',4)


def test_fusion_shrinkage_and_validity():
    f={'gene':np.ones((2,1))}; km=np.linspace(.9,.6,25); g=np.linspace(.8,.3,25); p=np.linspace(.9,.5,25)
    models={a:[dict(features=[],curve=km if a==v3.KM else g if a==v3.BAG[0] else p)] for a in v3.BASE}
    b=dict(models=models,params=dict(w=.75,alpha=.25)); s=v3.predict(b,f)
    np.testing.assert_allclose(s[v3.ARMS[7]],np.tile((g+p)/2,(2,1)))
    np.testing.assert_allclose(s[v3.PRIMARY],np.tile(.25*(.75*g+.25*p)+.75*km,(2,1)))
    b['params']['alpha']=0.; s=v3.predict(b,f); np.testing.assert_array_equal(s[v3.PRIMARY],s[v3.KM]); assert np.isnan(v2.stability([s[v3.PRIMARY]]*2)['mean_resample_rho'])


def test_bootstrap_refits_and_original_match(dataset):
    dev,ext,gmt,u,_=dataset; x,uni,p,t,e,path,m=v2.load_inputs(dev,gmt,u); plan=v2.plan_features(uni,path); f=v2.features(x,plan,False); cfg=v3.Config(stability_draws=3,members=3,resamples=2)
    pars,df=v3.tune(f,t,e,cfg,2026); orig,_=v2.tune(f,t,e,cfg.v2(),2026,arms=tuple(v3.BRANCH.values()))
    assert pars['penalties'][v3.ARMS[1]]==orig[v3.BRANCH['gene']]; assert pars['penalties'][v3.ARMS[2]]==orig[v3.BRANCH['multi']]
    b=v3.fit_bundle(f,t,e,cfg,pars,2026); assert all(len(b['models'][a])==3 for a in v3.BAG)
    for a,branch in zip(v3.ARMS[1:3],v3.BRANCH.values()):
        orig_m=v2.fit_arm(f,t,e,branch,orig[branch],cfg.v2(),2026); np.testing.assert_allclose(v2.predict(orig_m,f),v3.predict(b,f)[a],atol=1e-14)
    sub=list(v3.refits(f,t,e,cfg,pars,2026)); assert len(sub)==2; assert all(len(z['models'][a])==3 for z in sub for a in v3.BAG)
    assert sub[0]['models'][v3.BAG[0]][0]['features']!=sub[1]['models'][v3.BAG[0]][0]['features']
    other=v3.fit_bundle(f,t,e,cfg,pars,2026); np.testing.assert_array_equal(v3.predict(b,f)[v3.PRIMARY],v3.predict(other,f)[v3.PRIMARY])


def test_heldout_outcomes_and_values_isolated(dataset):
    dev,ext,gmt,u,_=dataset; x,uni,p,t,e,path,m=v2.load_inputs(dev,gmt,u); plan=v2.plan_features(uni,path); cfg=v3.Config(stability_draws=2,members=2,resamples=2)
    tr=np.arange(36); f=v2.features(x,plan,False); params,_=v3.tune(v2.subset(f,tr),t[tr],e[tr],cfg,2026)
    x[36:]=x[36:,::-1]; t[36:]=t[36:][::-1]; e[36:]=1-e[36:]; f2=v2.features(x,plan,False); params2,_=v3.tune(v2.subset(f2,tr),t[tr],e[tr],cfg,2026)
    assert params==params2
    a=v3.fit_bundle(v2.subset(f,tr),t[tr],e[tr],cfg,params,2026); b=v3.fit_bundle(v2.subset(f2,tr),t[tr],e[tr],cfg,params2,2026)
    for arm in v3.ARMS: np.testing.assert_array_equal(v3.predict(a,f)[arm],v3.predict(b,f)[arm])


def test_full_cv_lock_external(dataset):
    dev,ext,gmt,u,root=dataset; old={p.name:v1.sha(p) for p in u.iterdir()}
    for name in (v1.EXT_SAMPLE,v1.EXT_PATIENT,v1.EXT_EXPRESSION): (ext/name).rename(ext/(name+'.hidden'))
    cfg=v3.Config(stability_draws=2,members=2,resamples=2)
    cv=v3.cv(dev,gmt,u,root/'cv3',cfg); d=pd.read_csv(cv/'fold_metrics.csv'); assert len(d)==700 and set(d.arm)==set(v3.ARMS)
    assert (d[d.scenario=='monotone_scale'].mean_abs_risk_change<1e-12).all()
    assert (d[d.arm==v3.KM].harrell_c==.5).all()
    with np.load(cv/'oof_clean_grid.npz') as z: assert z['survival'].shape==(2,10,48,25) and np.isfinite(z['survival']).all()
    with pytest.raises(FileExistsError): v3.cv(dev,gmt,u,cv,cfg)
    model=v3.lock(dev,gmt,u,cv,root/'model3'); assert {p.name:v1.sha(p) for p in u.iterdir()}==old
    for name in (v1.EXT_SAMPLE,v1.EXT_PATIENT,v1.EXT_EXPRESSION): (ext/(name+'.hidden')).rename(ext/name)
    ev=v3.evaluate(model,ext,root/'eval3','synthetic endpoint',30); m=json.loads((ev/'manifest.json').read_text()); assert m['completed'] and m['n']==48 and m['confirmation_requires_untouched_cohort']
    assert len(pd.read_csv(ev/'external_metrics.csv'))==10; assert len(pd.read_csv(ev/'external_bootstrap.csv'))==19*7
    with pytest.raises(FileExistsError): v3.evaluate(model,ext,ev,'synthetic',30)
    with open(model/'bundle.json','a') as f: f.write('\n')
    with pytest.raises(ValueError,match='integrity'): v3.evaluate(model,ext,root/'bad','synthetic',30)
