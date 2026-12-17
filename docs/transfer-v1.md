# StabPathSurv-Transfer v1 — Nibi execution guide

[Project overview](../README.md) · [Required base modules and inputs](setup.md) · [Method specification](../report/supplement/methods/METHOD_SPECIFICATION_PATHWAY_TRANSFER.md) · [Original test record](../report/supplement/methods/TEST_REPORT_PATHWAY_TRANSFER.txt)

This guide describes the original development protocol. The [report](../report/RBN_Comprehensive_Report.pdf) gives the completed results. Run the commands from the combined RBN project root after following the [setup guide](setup.md).

**Gene-expression-only survival prediction.** An additive patch for the existing RBN project. It does not replace existing modules, data, environments, results or the original `results/pathway_mlp_locked_v1/model`.

## Why a new version?

The processed AC-ICAM / Sidra-LUMC cohort (`coad_silu_2022`) has 348 matched expression/clinical samples, but only 161/256 (62.89%) exact symbol matches to the previously locked model, and a 5.343 development-SD median absolute mean shift among those genes. Its normalized counts are not established as compatible TPM measurements. Do not feed them into the old model or reinterpret them as TPM. The new study restricts the feature universe by shared Reactome assay annotation and uses within-patient ranks rather than trying to rescale AC-ICAM counts into TPM.

The primary **rank_masked** model is prespecified. **rank** is its no-masking ablation; **abundance** is the matched conventional pipeline control for TCGA internal tests. Neither rank method is guaranteed to transfer under gene-specific distortions. No clinical predictor is used in any arm.

## 1. Set up the environment

```bash
source .venv/bin/activate
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p logs
python -m pytest -q tests/test_pathway_transfer.py
```

Uses the existing RBN dependencies (NumPy, pandas, SciPy, scikit-learn, PyTorch; pytest for tests) and existing `model.py`, `features.py`, `losses.py`, `train.py`. No new package installs or raw RNA-seq downloads. The scripts use your default Slurm allocation. Supply `--account` to `sbatch` if your cluster requires it. Run from RBN root. Existing original locked bundle is not touched.

## 2. Run development-only comparison and lock

```bash
mkdir -p logs
sbatch slurm/pathway_transfer_develop_cpu.sbatch
squeue -u "$USER"
```

This runs three phases in sequence: **universe → CV → fit**. Default paths:

- `data/processed/coad_patient_expression.npz`
- `data/processed/coad_patient_clinical.csv`
- `data/pathways/ReactomePathways.gmt`
- `data/external/_staging/cbioportal_datahub/public/coad_silu_2022/data_mrna_seq_expression.txt`

External assay gene names are read for universe construction; a whole-file SHA-256 fingerprints the external measurement file. No external numeric expression values or external patient outcomes are used by the fitting/CV algorithms. CV and fit do not open external files at all. The job includes 5-fold × 2-repeat event-stratified CV, 5 model seeds per fold and arm, 10 epochs per seed, plus 10 full-development fits (five seeds each for both rank arms). This is 150 CV fits and 10 final fits, with CPU memory/time requests chosen conservatively, not measured on Nibi. All variants use the original `GraphSurvivalNet(mode=pathway_mlp, clinical_dim=0)` architecture, 32 hidden units, dropout .25, learning rate .001, weight decay .001, batch size 32. No hyperparameter search, no early stopping on validation outcomes.

The shared universe defaults to unique exact case-sensitive symbol matches with unambiguous case-insensitive uniqueness in both sources, restricted to human Reactome membership. Identity from symbol matching remains provisional, not verified historical Ensembl annotation. Optional `--crosswalk` is supported at the universe step only; CSV fields `ensembl_id,external_symbol,evidence` require manually verified annotation evidence. No fuzzy matching or automated alias substitution. Use the default exact-symbol run unless you have an externally documented crosswalk to use **before** fitting. A new crosswalk requires new output folders and a new protocol.

Run commands individually if necessary:

```bash
ROOT=results/pathway_transfer_v1
python scripts/run_pathway_transfer.py universe --out "$ROOT/universe"
python scripts/run_pathway_transfer.py cv --universe "$ROOT/universe" --out "$ROOT/cv"
python scripts/run_pathway_transfer.py fit --universe "$ROOT/universe" --cv-dir "$ROOT/cv" --out "$ROOT/model"
```

Every phase refuses to overwrite an existing output directory. If a job fails, inspect the logs and preserve completed directories. Resume using individual commands only after moving the **incomplete new transfer phase** directory aside to a uniquely named backup. Never delete or overwrite the original `pathway_mlp_locked_v1` bundle. The default CV protocol must complete before fit; a reduced smoke CV cannot be used to lock the model. Fit uses the predeclared arms, not a winner picked from CV. Checksums bind the universe, development expression and clinical files, code and model artifacts.

## 3. Inspect the development outputs

```bash
ROOT=results/pathway_transfer_v1
cat "$ROOT/universe/manifest.json"
cat "$ROOT/model/model_manifest.json"
python - <<'PY'
import pandas as pd
p='results/pathway_transfer_v1/cv/cv_summary.csv'
d=pd.read_csv(p)
cols=['arm','scenario','harrell_c_mean','mean_auc_1_2_3y_mean','ibs_1_3y_mean','mean_seed_rho_mean','mean_abs_risk_change_mean','risk_rho_vs_clean_mean']
print(d[cols].round(4).to_string(index=False))
PY
```

Stress scenarios are paired across arms and folds: clean, common monotone scale shift (`3x+2`), gene-specific synthetic scaling/offsets, random assay-wide gene omissions (10%, 20%, 35%), and a 20% low-abundance gene omission defined only from each training fold. See the method specification for metrics. Perturbations are diagnostics, not evidence that the actual external assay shift is solved. Do not change the model according to external results. CV is developmental; TCGA has already been used repeatedly for method development.

## 4. Review OS endpoint and run external evaluation separately

AC-ICAM is an independent published cohort (Roelands et al., Nature Medicine 2023, https://doi.org/10.1038/s41591-023-02324-5). The original clinical file has `OS_STATUS` and `OS_MONTHS`. The exact time origin and equivalence to the development endpoint must be confirmed from study documentation by the investigator. cBioPortal's generic FAQ (https://docs.cbioportal.org/user-guide/faq/) explains that OS months may begin at different starting points, so column names alone do not verify comparability. Inspect metadata without dumping patient rows:

```bash
python - <<'PY'
from pathlib import Path
p=Path('data/external/_staging/cbioportal_datahub/public/coad_silu_2022/data_clinical_patient.txt')
with p.open() as f:
    lines=[]
    for line in f:
        if line.startswith('#'): lines.append(line.rstrip('\n').lstrip('#').split('\t'))
        else:
            header=line.rstrip('\n').split('\t'); break
for col in ['OS_MONTHS','OS_STATUS']:
    i=header.index(col)
    print(col, [r[i] for r in lines if len(r)==len(header)])
PY
```

If verified, set `OS_ORIGIN_STATUS=verified` and `OS_ORIGIN_NOTE` to the actual documented time origin and source **for both cohorts**. If not verified, the following command is explicitly an exploratory endpoint-origin sensitivity evaluation, **not** a definitive validation claim:

```bash
export OS_ORIGIN_STATUS=unverified
export OS_ORIGIN_NOTE='OS_MONTHS converted to days; exact time origins and equivalence not yet independently verified; exploratory sensitivity evaluation only.'
sbatch slurm/pathway_transfer_external_cpu.sbatch
```

Run only after successful transfer model lock. The code checks the fixed expression source fingerprint, gene mapping, sample alignment, primary sample labels, unique patient IDs, non-overlap of recorded patient IDs and model file checksums. Different study identifiers alone are not proof of cohort independence. The external job uses frozen ranks, preprocessing, pathways, weights and five-seed averaging, with no external recalibration, no outcome-based selection, and no tuning. Known AC-ICAM aggregate event counts were inspected previously; no individual external outcome is used by fitting. External cohort outcomes are used for evaluation, including estimation of evaluation-cohort censoring weights. The primary analysis is **assay-adapted, outcome-held-out external evaluation**, not an untouched-assay validation. A further cohort with harmonized endpoint and gene annotation is recommended for independent confirmation.

```bash
ROOT=results/pathway_transfer_v1
cat "$ROOT/external_ac_icam/external_metrics.csv"
cat "$ROOT/external_ac_icam/external_bootstrap.csv"
cat "$ROOT/external_ac_icam/external_calibration.csv"
cat "$ROOT/external_ac_icam/manifest.json"
```

## Outputs

| Folder | Key contents |
|---|---|
| `universe` | `universe.csv`, annotation/provenance `manifest.json` |
| `cv` | `cv_summary.csv`, `fold_metrics.csv`, `oof_predictions.csv`, `paired_cindex_differences.csv`, `fold_seed_metrics.csv`, `seed_training.csv`, `fold_selected_genes.csv`, `fold_pathways.csv`, `manifest.json` |
| `model` | `model_manifest.json`, `rank_preprocessor.json`, `universe.csv`, `development_ids.json`, ten `.pt` checkpoints |
| `external_ac_icam` | `external_metrics.csv`, `external_bootstrap.csv` (including paired rank-masked minus rank differences), `external_predictions.csv`, `external_survival_grid.npz`, `external_calibration.csv`, `external_rank_shift.csv`, `external_gene_coverage.csv`, `external_pathway_coverage.csv`, `external_seed_metrics.csv`, `manifest.json` |

Do not submit patient-level predictions, clinical or expression data to third parties if restricted by data-use terms. Use aggregate metrics for public reporting.

## Verification and limitations

The package was tested locally against the original RBN base extracted from `StabPathSurv_Nibi.zip`. Six new tests include the entire default CV → lock → external-evaluation sequence using synthetic data, annotation and outcome isolation, rank invariance, missing-value handling, metric checks and integrity guards. Two original core tests were run as well. A separate reduced smoke run used the actual TCGA processed data (434 patients, 95 deaths) with synthetic pathway sets and synthetic external gene labels. This confirms data-loading compatibility only; it is not a real performance experiment. The real Reactome GMT and full AC-ICAM matrix are not available in the local test environment. These early local tests preceded the Nibi experiments summarized in the report. The existing model emits a harmless PyTorch zero-element initialization warning for `clinical_dim=0`.
