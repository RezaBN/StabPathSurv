import json
import numpy as np
import pandas as pd
import pytest
import torch
from stabpath_surv import pathway_transfer as tr


def test_rank_invariance_and_ties():
    a=np.array([[0,0,1,3],[2,1,0,4]],float)
    r=tr.rank_transform(a)
    np.testing.assert_array_equal(r,tr.rank_transform(7*a+4))
    np.testing.assert_array_equal(r[0],[.25,.25,.625,.875])
    b=a.copy(); b[:,1]=np.nan
    assert np.isnan(tr.rank_transform(b)[:,1]).all()
    np.testing.assert_allclose(tr.rank_transform(a[:1]),r[:1])


def test_missing_not_zero_and_frozen_pathway():
    pre=dict(selected_indices=[0,1,2],gene_mean=[.3,.4,.5],gene_scale=[.2,.2,.2],pathway_gene_indices=[[0,1,2]])
    v=np.array([[.5,np.nan,.7]],np.float32)
    np.testing.assert_allclose(tr.pathway_features(v,pre),[[2/3]],rtol=1e-6)
    np.testing.assert_allclose(tr.pathway_features(np.array([[.5,0,.7]],np.float32),pre),[[0]],atol=1e-6)


def test_metrics_hand_calculation():
    t=np.array([100.,2000.]); e=np.array([1,1]); s=np.tile([[.1],[.9]],(1,25))
    m=tr.metrics(t,e,s)
    assert m['harrell_c']==1 and m['auc_1y']==1 and m['auc_3y']==1
    assert m['ibs_1_3y']==pytest.approx(.01)
    assert tr.observed_survival(t,e,365.25)==.5
    assert tr.cindex(t,e,np.array([1.,1.]))==.5
    assert tr.cindex(np.array([1.,1.]),np.array([1,0]),np.array([1.,0.]))==1
    assert np.isnan(tr.metrics(np.array([1.,2.]),e,s)['ibs_1_3y'])
    times,g=tr.censor_km(np.array([1.,2.,3.]),np.array([0,1,1]))
    np.testing.assert_allclose(g,[1,2/3,2/3,2/3])


@pytest.fixture
def dataset(tmp_path):
    rng=np.random.default_rng(42); n=30; genes=160
    dev=tmp_path/'dev'; ext=tmp_path/'ext'; dev.mkdir(); ext.mkdir()
    ids=np.array([f'ENSG{i:011d}' for i in range(genes)]); syms=np.array([f'G{i:03}' for i in range(genes)])
    p=np.array([f'DEV{i:03}' for i in range(n)]); x=rng.uniform(0,8,(n,genes)).astype(np.float32)
    t=np.linspace(60,2000,n); e=np.tile([0,1],n//2)
    np.savez_compressed(dev/tr.DEV_EXPRESSION,X=x,gene_ids=ids,gene_symbols=syms,patient_ids=p)
    pd.DataFrame(dict(patient_id=p,time_days=t,event=e)).to_csv(dev/tr.DEV_CLINICAL,index=False)
    gmt=tmp_path/'pathways.gmt'
    gmt.write_text('\n'.join('\t'.join([f'P{i}',f'R-HSA-{i}',*syms[i:i+50]]) for i in range(0,100,10)))
    samples=[f'EXT{i:03}-S' for i in range(n)]; patients=[f'EXT{i:03}' for i in range(n)]
    em=pd.DataFrame((x*3+2).T,columns=samples); em.insert(0,'Hugo_Symbol',syms)
    em.iloc[::-1].to_csv(ext/tr.EXT_EXPRESSION,sep='\t',index=False)
    pd.DataFrame(dict(SAMPLE_ID=samples,PATIENT_ID=patients,SAMPLE_TYPE='Primary')).iloc[::-1].to_csv(ext/tr.EXT_SAMPLE,sep='\t',index=False)
    pd.DataFrame(dict(PATIENT_ID=patients,OS_MONTHS=t*12/365.25,OS_STATUS=np.where(e==1,'1:DECEASED','0:LIVING'))).iloc[::-1].to_csv(ext/tr.EXT_PATIENT,sep='\t',index=False)
    return dev,ext,gmt,tmp_path


def test_annotation_and_outcome_free_universe(dataset):
    dev,ext,gmt,root=dataset
    (ext/tr.EXT_PATIENT).unlink()
    udir=tr.build_universe(dev,gmt,ext,root/'u')
    u,m=tr.get_universe(udir)
    assert len(u)==140 and not m['external_outcomes_used'] and not m['external_values_used']
    with open(udir/'universe.csv','a') as f: f.write('\n')
    with pytest.raises(ValueError,match='integrity'): tr.get_universe(udir)


def test_curated_crosswalk_and_duplicate_rejection(dataset):
    dev,ext,gmt,root=dataset
    path=ext/tr.EXT_EXPRESSION; a=pd.read_csv(path,sep='\t'); a.loc[a.Hugo_Symbol=='G000','Hugo_Symbol']='OLD_G000'
    a=pd.concat([a,a[a.Hugo_Symbol=='G001']],ignore_index=True); a.to_csv(path,sep='\t',index=False)
    mapping=root/'mapping.csv'; pd.DataFrame([dict(ensembl_id='ENSG00000000000',external_symbol='OLD_G000',evidence='synthetic verified mapping')]).to_csv(mapping,index=False)
    u,_=tr.get_universe(tr.build_universe(dev,gmt,ext,root/'u',mapping))
    assert 'G001' not in set(u.gene_symbol)
    assert u.loc[u.gene_symbol=='G000','external_symbol'].item()=='OLD_G000'


def test_cv_lock_evaluate_default_protocol(dataset):
    torch.set_num_threads(1)
    dev,ext,gmt,root=dataset
    u=tr.build_universe(dev,gmt,ext,root/'u')
    for name in (tr.EXT_SAMPLE,tr.EXT_PATIENT): (ext/name).rename(ext/(name+'.hidden'))
    cv=tr.run_cv(dev,gmt,u,root/'cv')
    f=pd.read_csv(cv/'fold_metrics.csv'); assert len(f)==210
    pred=pd.read_csv(cv/'oof_predictions.csv')
    clean=pred[(pred.arm=='rank')&(pred.scenario=='clean')].sort_values(['repeat','patient_id'])
    scaled=pred[(pred.arm=='rank')&(pred.scenario=='monotone_scale')].sort_values(['repeat','patient_id'])
    np.testing.assert_array_equal(clean.risk_3y.to_numpy(),scaled.risk_3y.to_numpy())
    assert clean.groupby('repeat').patient_id.nunique().tolist()==[30,30]
    locked=tr.fit_locked(dev,gmt,u,root/'model',cv)
    assert len(list(locked.glob('*.pt')))==10
    for name in (tr.EXT_SAMPLE,tr.EXT_PATIENT): (ext/(name+'.hidden')).rename(ext/name)
    result=tr.evaluate(locked,ext,root/'eval','synthetic shared time origin',30)
    m=json.loads((result/'manifest.json').read_text()); assert m['completed'] and m['n']==30 and m['selected_coverage']==1
    assert len(pd.read_csv(result/'external_predictions.csv'))==60
    assert len(pd.read_csv(result/'external_bootstrap.csv'))==18
    with pytest.raises(FileExistsError): tr.evaluate(locked,ext,result,'synthetic',30)
    # Detect any change to the external measurement file after the annotation freeze.
    raw=ext/tr.EXT_EXPRESSION; original=raw.read_bytes(); raw.write_bytes(original+b'\n')
    with pytest.raises(ValueError,match='source changed'): tr.evaluate(locked,ext,root/'changed','synthetic',30)
    raw.write_bytes(original)
    with open(locked/'rank_preprocessor.json','a') as f: f.write('\n')
    with pytest.raises(ValueError,match='hash mismatch'): tr.evaluate(locked,ext,root/'bad','synthetic',30)
