"""Read-only verification of the frozen v3 AC-ICAM result folder."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np

ARMS=('B0_KM','B1_original_B3','B2_original_M5','M1_calibrated_gene',
      'M2_calibrated_multiview','M3_bagged_gene','M4_bagged_multiview',
      'M5_equal_fusion','M6_optimized_fusion','M7_CASR_Surv')

def check(root):
    root=Path(root); ext=root/'external_ac_icam'
    manifest=json.loads((ext/'manifest.json').read_text())
    assert manifest['completed'] and manifest['primary']=='M7_CASR_Surv'
    assert manifest['confirmation_requires_untouched_cohort']
    ledger=json.loads(Path(__file__).with_name('v3_external_reported_hashes.json').read_text())
    assert manifest['result_hashes']==ledger, 'Manifest does not match the recorded audit ledger'
    for name,expected in ledger.items():
        assert hashlib.sha256((ext/name).read_bytes()).hexdigest()==expected, name
        print(name,'PASS')
    with np.load(ext/'external_survival_grid.npz',allow_pickle=False) as z:
        ids=z['patient_ids']; grid=z['grid_days']
        assert ids.shape==(348,) and len(np.unique(ids))==348
        assert grid.shape==(25,) and np.allclose(grid,np.linspace(365.25,1095.75,25))
        for arm in ARMS:
            x=z[arm]; assert x.shape==(348,25), arm
            assert np.isfinite(x).all() and (x>=-1e-7).all() and (x<=1+1e-7).all(),arm
            assert (np.diff(x,axis=1)<=1e-7).all(),arm
            print(arm,'finite / bounded / monotone PASS')
        m3=z['M3_bagged_gene'];m6=z['M6_optimized_fusion'];m7=z['M7_CASR_Surv'];km=z['B0_KM']
        print('M3-M6 maximum difference:',np.abs(m3-m6).max())
        print('M7 theoretical maximum difference:',np.abs(m7-(.75*m3+.25*km)).max())
        assert np.allclose(m3,m6,atol=1e-7,rtol=0)
        assert np.allclose(m7,.75*m3+.25*km,atol=1e-7,rtol=0)
    print('Read-only audit PASS (not patient provenance or endpoint certification)')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('v3_root');check(p.parse_args().v3_root)
