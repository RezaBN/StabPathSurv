# StabPathSurv-Transfer v2 — Nibi execution guide

[Project overview](../README.md) · [Required base modules and inputs](setup.md) · [Method specification](../report/supplement/methods/METHOD_SPECIFICATION_PATHWAY_TRANSFER_V2.md) · [Original test record](../report/supplement/methods/TEST_REPORT_PATHWAY_TRANSFER_V2.txt)

This guide describes the original development protocol. The [report](../report/RBN_Comprehensive_Report.pdf) gives the completed results. Run the commands from the combined RBN project root after following the [setup guide](setup.md).

Stable Relative Pathway Survival Learning. Research software, not a clinical prediction system. Primary method: `M5_stable_multiview`.

## Set up the environment

Prerequisites: the existing RBN environment, Transfer v1 source, completed `results/pathway_transfer_v1/universe/{universe.csv,manifest.json}`, original processed TCGA data, and the same Reactome GMT. The v1 universe and source are used read-only. No new packages are required beyond numpy, pandas, scipy, sklearn, torch and pytest already used in RBN. No scikit-survival or lifelines is needed by v2 itself. Use the v1 source under `src/stabpath_surv/`. The release omits v1 weights and individual results.

```bash
source .venv/bin/activate
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p logs
python -m pytest -q tests/test_pathway_transfer_v2.py
```

Expected: `5 passed`. For the combined regression suite (if the original test files are installed): `python -m pytest -q tests/test_core.py tests/test_pathway_transfer.py tests/test_pathway_transfer_v2.py`. Local reference: 13 passed, five pre-existing PyTorch zero-size tensor warnings from v1.

## 1. Development and final lock

```bash
sbatch slurm/pathway_transfer_v2_develop_cpu.sbatch
```

This executes the 5-fold × 2-repeat outer CV, 3-fold inner CV and final fitting on TCGA only. Every arm is evaluated on the same seven held-out scenarios. The final fit re-tunes penalties using 3-fold CV on full eligible TCGA and saves all ten models with training-only baseline curves and five subsample fits per genomic arm for stability analysis. A primary arm is fixed, not selected from outer-fold or AC-ICAM performance. The output root is `results/pathway_transfer_v2/`; existing output directories cause a failure rather than overwrite. The SLURM allocation is 4 CPUs, 24 GiB and 6 h wall-time, not a runtime estimate; CPU math is deliberately single-threaded. See the report for the later Nibi experiment.

```bash
squeue -u "$USER"
# Replace JOB_ID with the returned ID.
sacct -j JOB_ID --format=JobID,JobName,State,ExitCode,Elapsed,MaxRSS,AllocCPUS
```

If CV completes but locking fails, examine logs. After fixing the cause, run the lock subcommand with a new, non-existing output path. Never remove earlier results just to rerun. Example (within a suitable allocation):

```bash
python scripts/run_pathway_transfer_v2.py lock \
  --cv-dir results/pathway_transfer_v2/cv \
  --out results/pathway_transfer_v2/model_retry
```

Do not use a partial or incomplete manifest. For a fresh alternative experiment use the CLI `cv --out NEW_DIR` and `lock --cv-dir NEW_DIR --out NEW_MODEL_DIR`, leaving all prior folders intact. Reduced configuration flags are for smoke testing, not scientific default results. `python scripts/run_pathway_transfer_v2.py cv --help` lists flags.

## 2. Read development results before external evaluation

```bash
python - <<'PY'
import pandas as pd, json
from pathlib import Path
r=Path('results/pathway_transfer_v2')
d=pd.read_csv(r/'cv/cv_summary.csv')
cols=['arm','scenario','harrell_c_mean','mean_auc_1_2_3y_mean','ibs_1_3y_mean','brier_skill_vs_KM_mean','risk_sd_mean','risk_range_mean','individualization_ibs_gain_mean','mean_resample_rho_mean','valid_resample_pairs_mean','near_constant_flag_mean','risk_rho_vs_clean_mean','mean_abs_risk_change_mean']
print('===== CLEAN =====')
print(d.loc[d.scenario=='clean',cols].round(6).to_string(index=False))
print('===== ROBUSTNESS =====')
print(d[['arm','scenario','harrell_c_mean','ibs_1_3y_mean','brier_skill_vs_KM_mean','risk_rho_vs_clean_mean','mean_abs_risk_change_mean']].round(6).to_string(index=False))
p=pd.read_csv(r/'cv/paired_differences.csv')
print('===== PAIRED CLEAN DIFFERENCES =====')
print(p[p.scenario=='clean'].round(6).to_string(index=False))
for f in ['cv/inner_tuning.csv','cv/solver_diagnostics.csv','cv/resample_solver_diagnostics.csv']:
    q=pd.read_csv(r/f)
    print(f,'solver status:',q['converged'].value_counts(dropna=False).to_dict())
print('===== TARGETS =====')
print((r/'cv/targets.json').read_text())
print('===== CV MANIFEST =====')
print((r/'cv/manifest.json').read_text())
print('===== MODEL MANIFEST =====')
print((r/'model/model_manifest.json').read_text())
PY
```

Required outputs: `cv/fold_metrics.csv`, `cv/cv_summary.csv`, `cv/inner_tuning.csv`, `cv/paired_differences.csv`, `cv/selected_features.csv`, `cv/solver_diagnostics.csv`, `cv/resample_solver_diagnostics.csv`, `cv/oof_predictions.csv`, `cv/oof_clean_grid.npz`, `cv/feature_plan.json`, `cv/targets.json`, `cv/manifest.json`. Locked directory has ten named JSON models (including each genomic model's five refits), feature plan, universe, hashed development IDs, final inner tuning and manifest. There is no pickle or unsafe executable checkpoint format.

## 3. Exploratory AC-ICAM evaluation (separate job)

AC-ICAM was already evaluated in v1, and its outcomes informed this redesign. This is exploratory even if endpoint equivalence is later confirmed. It is not untouched validation. No external abundance comparator is produced because AC-ICAM normalized counts and TCGA log-transformed TPM-like abundance are incompatible. Both gene-independent baselines and all seven rank/relative genomic models are evaluated. The v1 assay expression file checksum must match; no alternative cohort can be relabeled as AC-ICAM. Do not select an arm or tune anything using this result.

After reviewing the internal results and model manifest:

```bash
export OS_ORIGIN_NOTE='OS time origin equivalence not independently verified; exploratory sensitivity evaluation only.'
sbatch slurm/pathway_transfer_v2_external_cpu.sbatch
```

If a later verified endpoint note is available, document its source rather than claiming verification by software. The default script uses `data/external/_staging/cbioportal_datahub/public/coad_silu_2022`. The evaluator checks the locked files and source hashes, patient ID overlap, and feature availability. It uses no external fitting, scaling, feature selection or recalibration. External cohort outcomes enter metrics, observed KM and evaluation-cohort censoring weights only.

```bash
python - <<'PY'
import pandas as pd
from pathlib import Path
r=Path('results/pathway_transfer_v2/external_ac_icam')
print(pd.read_csv(r/'external_metrics.csv').round(6).to_string(index=False))
b=pd.read_csv(r/'external_bootstrap.csv')
print(b[b.metric.isin(['harrell_c','mean_auc_1_2_3y','ibs_1_3y','brier_skill_vs_KM'])].round(6).to_string(index=False))
print(pd.read_csv(r/'external_calibration.csv').round(6).to_string(index=False))
print((r/'targets.json').read_text())
print((r/'manifest.json').read_text())
PY
```

Outputs: external metrics, paired bootstrap intervals, prediction CSV and survival grid NPZ, calibration-in-the-large, gene/pathway/selected-feature coverage, targets and manifest. Bootstrap intervals are conditional on locked predictions, not training or cohort uncertainty. Patient IDs should remain within the authorized research environment; share summaries, not individual-level files, when possible.

## 4. Interpretation and confirmation rule

The targets are descriptive research goals: mean internal C ≥0.58, external IBS skill ≥2% versus TCGA-fitted KM, and mean pairwise subsample risk Spearman ≥0.85 with all comparisons defined. No target is used to tune models, invert risk signs, select a seed or choose whether to disclose results. Review C, AUC, IBS, paired differences, risk range, diagnostic mean-only IBS, solver status and selection stability together. A model may meet robustness and still be uninformative. Brier skill of 0.02 means 2% relative reduction, not 2 percentage points of absolute Brier error. `near_constant_flag` is an operational flag for 3-year risk range <0.01 (one percentage point), not a universal criterion or objective. All undefined stability statistics are missing, not perfect stability. Inner tuning uses clean C only, with stronger penalty for ties; no external outcomes.

Confirmation requires a separately identified untouched colon-cancer cohort, independently established patient independence and consistent OS origin, a verified gene annotation mapping to the already frozen universe and documented assay comparability for rank ordering. Freeze the model, cohort eligibility, coverage rules, endpoints, metrics and comparisons before accessing that cohort's outcomes. Do not reselect the universe or primary model for it. A separate cohort adapter and protocol will be needed once the cohort is identified; the supplied evaluator is AC-ICAM-specific and intentionally has no confirmatory mode. No confirmatory cohort has been identified or evaluated in this package.
