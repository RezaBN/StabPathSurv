"""Exploratory matched CV contrasts, using the original fold-level v3 CSV; no writes."""
import argparse
import numpy as np
import pandas as pd
from scipy.stats import t

def run(path):
    df=pd.read_csv(path);df=df[df.scenario=='clean']
    for left,right in [('M3_bagged_gene','B1_original_B3'),('M3_bagged_gene','M1_calibrated_gene'),('M4_bagged_multiview','M2_calibrated_multiview'),('M5_equal_fusion','M3_bagged_gene'),('M7_CASR_Surv','M3_bagged_gene')]:
        a=df[df.arm==left];b=df[df.arm==right];m=a.merge(b,on=['repeat','fold'],suffixes=('_a','_b'),validate='one_to_one');assert len(m)==10
        assert (m.n_a==m.n_b).all() and (m.n_train_a==m.n_train_b).all()
        for metric in ['harrell_c','ibs_1_3y','brier_skill_vs_KM','mean_resample_rho']:
            z=m[metric+'_a']-m[metric+'_b']; good=np.isfinite(z);z=z[good];n=len(z)
            if n<2:continue
            ratio=(m.loc[good,'n_a']/m.loc[good,'n_train_a']).mean()
            se=z.std(ddof=1)*np.sqrt(1/n+ratio);q=t.ppf(.975,n-1)
            print(f'{left} minus {right} {metric}: n={n}, mean={z.mean():.6f}, approximate 95% CI [{z.mean()-q*se:.6f}, {z.mean()+q*se:.6f}]')
    print('Post-hoc descriptive contrasts, not multiplicity-adjusted inference. Undefined stability pairs are excluded; interpret M7 stability with caution.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('fold_metrics_csv');run(p.parse_args().fold_metrics_csv)
