#!/usr/bin/env python
"""Read-only summary of CASR-Surv development or exploratory external results."""
import argparse
from pathlib import Path
import pandas as pd

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--root',default='results/pathway_transfer_v3')
p.add_argument('--external',action='store_true')
a=p.parse_args(); root=Path(a.root)
pd.set_option('display.width',250); pd.set_option('display.max_columns',None)
def show(d): print(d.round(6).to_string(index=False))
if not a.external:
    cv=root/'cv'; d=pd.read_csv(cv/'cv_summary.csv')
    cols=['arm','harrell_c_mean','mean_auc_1_2_3y_mean','ibs_1_3y_mean','brier_skill_vs_KM_mean','risk_sd_mean','individualization_ibs_gain_mean','mean_resample_rho_mean','valid_resample_pairs_mean','near_constant_flag_mean']
    print('\n===== CLEAN PERFORMANCE ====='); show(d[d.scenario=='clean'][cols])
    print('\n===== ROBUSTNESS ====='); show(d[['arm','scenario','harrell_c_mean','ibs_1_3y_mean','risk_rho_vs_clean_mean','mean_abs_risk_change_mean']])
    print('\n===== SELECTED INNER PARAMETERS ====='); t=pd.read_csv(cv/'inner_tuning.csv'); show(t[t.selected][['repeat','fold','arm','stage','value']].drop_duplicates())
    print('\n===== PAIRED CLEAN DIFFERENCES ====='); z=pd.read_csv(cv/'paired_differences.csv'); show(z[z.scenario=='clean'])
    print('\n===== SOLVER COUNTS =====')
    for fname in ['solver_diagnostics.csv','resample_solver_diagnostics.csv']:
        q=pd.read_csv(cv/fname); print(fname,q.converged.value_counts(dropna=False).to_dict())
    print('\n===== TARGETS ====='); print((cv/'targets.json').read_text())
    print('\n===== FINAL MODEL PARAMETERS ====='); import json; m=json.loads((root/'model/model_manifest.json').read_text()); print(json.dumps({k:m[k] for k in ['locked','default_protocol','primary','params','patients','events','config','confirmation_requires_untouched_cohort']},indent=2))
    print('\n===== TOP FEATURE FREQUENCIES ====='); f=pd.read_csv(root/'model/feature_frequency.csv'); show(f.groupby('arm',sort=False).head(10))
else:
    ext=root/'external_ac_icam'; d=pd.read_csv(ext/'external_metrics.csv')
    print('\n===== EXTERNAL PERFORMANCE ====='); show(d.sort_values('harrell_c',ascending=False))
    print('\n===== BOOTSTRAP INTERVALS ====='); b=pd.read_csv(ext/'external_bootstrap.csv'); show(b[b.metric.isin(['harrell_c','mean_auc_1_2_3y','ibs_1_3y','brier_skill_vs_KM'])])
    print('\n===== CALIBRATION ====='); show(pd.read_csv(ext/'external_calibration.csv'))
    print('\n===== TARGETS ====='); print((ext/'targets.json').read_text())
    print('\n===== MANIFEST ====='); print((ext/'manifest.json').read_text())
