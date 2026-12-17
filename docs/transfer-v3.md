# StabPathSurv-Transfer v3 / CASR-Surv

[Project overview](../README.md) · [Required base modules and inputs](setup.md) · [Method specification](../report/supplement/methods/METHOD_SPECIFICATION_PATHWAY_TRANSFER_V3.md) · [Original test record](../report/supplement/methods/TEST_REPORT_PATHWAY_TRANSFER_V3.txt)

This guide describes the original development protocol. The [report](../report/RBN_Comprehensive_Report.pdf) gives the completed results. Run the commands from the combined RBN project root after following the [setup guide](setup.md).

Calibration-Aware Stable Rank Survival Learning, a gene-expression-only, additive RBN experiment. Requires the Transfer v1 and v2 modules, existing v1 universe and original processed TCGA data/Reactome GMT. No new Python dependencies. No existing source, result, model or data file is modified. This is developmental research, not a clinical prediction system.

## Set up the environment on Nibi

```bash
source .venv/bin/activate
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p logs
python -m pytest -q tests/test_pathway_transfer_v3.py
```

Expected: five tests pass. The new tests reuse the synthetic fixture from the installed v2 tests. The quick end-to-end test uses the full 5x2 outer/3-fold inner schedule but only two ensemble members, two stability draws and two independent refits for speed. It is not a scientific experiment. The default CLI uses 30 members, 12 stability draws and five refits.

## Development run

```bash
sbatch slurm/pathway_transfer_v3_develop_cpu.sbatch
```

The Slurm job requests 4 CPUs, 24 GiB of memory and a 12-hour wall-time limit. It uses the default allocation and runs on CPUs. Single-threaded numerical operations, sequential model fits. The limit is not a runtime prediction. There are 16,500 iterative Cox fits in the full default development + final lock protocol (reused fits across comparator arms, excluding closed-form KM). This is substantially more work than v2. Logs print completed folds and selected weights.

```bash
squeue -u "$USER"
find logs -type f -name '*transfer-v3-dev*' -exec tail -n 10 {} \;
# Substitute the job ID returned by sbatch:
sacct -j JOBID --format=JobID,JobName,State,ExitCode,Elapsed,MaxRSS,AllocCPUS
```

Outputs are isolated at `results/pathway_transfer_v3/cv` and `results/pathway_transfer_v3/model`. Each stage refuses to overwrite an existing directory. If CV succeeds but locking fails, inspect the error and rerun only lock into a NEW output directory; do not delete or overwrite prior results. For an interrupted CV, choose a new output directory. Manual commands:

```bash
python scripts/run_pathway_transfer_v3.py cv --out results/pathway_transfer_v3_retry/cv
python scripts/run_pathway_transfer_v3.py lock --cv-dir results/pathway_transfer_v3_retry/cv --out results/pathway_transfer_v3_retry/model
```

The default development inputs are `data/processed`, `data/pathways/ReactomePathways.gmt`, and `results/pathway_transfer_v1/universe`. CLI options `--development-dir`, `--gmt`, `--universe` are available for both CV and lock. Non-default configurations are marked in manifests; do not report smoke tests as default results.

## Summarize the internal results

```bash
python scripts/summarize_pathway_transfer_v3.py
```

Inspect `cv/cv_summary.csv`, `cv/paired_differences.csv`, `cv/targets.json`, `cv/inner_tuning.csv`, `cv/feature_frequency.csv`, `cv/resample_feature_frequency.csv`, `model/model_manifest.json`, and `model/final_inner_tuning.csv`. Original B3/M5 clean predictions should reproduce v2 when using the same inputs/code/config; resampling diagnostics intentionally use the new common refit schedule. Check for unsupported metrics and NaN stability, rather than treating them as zeros.

## Exploratory AC-ICAM evaluation

After reviewing the internal results and model manifest, run:

```bash
export OS_ORIGIN_NOTE="OS time origin equivalence not independently verified; exploratory sensitivity evaluation only."
sbatch slurm/pathway_transfer_v3_external_cpu.sbatch
```

This evaluates all ten arms, including the KM comparator. The assay input is the same cBioPortal `coad_silu_2022` matrix already downloaded in `data/external/_staging/cbioportal_datahub/public/coad_silu_2022`; expression checksum must match the v1 universe manifest. No training or recalibration occurs. The external script requests 4 CPUs, 16 GiB and 4 hours wall time. It checks every locked file hash, patient ID overlap and selected-feature coverage across every ensemble member and stability refit. It writes predictions, calibration, coverage, bootstrap intervals and a manifest into a new `results/pathway_transfer_v3/external_ac_icam` directory.

```bash
python scripts/summarize_pathway_transfer_v3.py --external
```

The evaluator is explicitly AC-ICAM-only and does not have a switch to claim confirmatory validation. If using a retry directory, call the CLI `evaluate --model-dir ... --out ... --os-origin-note ...` directly and summarize with `--root ...`.

## File outputs

- CV: `cv_summary.csv`, `fold_metrics.csv`, `inner_tuning.csv`, `paired_differences.csv`, `oof_predictions.csv`, `oof_clean_grid.npz`, `selected_features.csv`, `feature_frequency.csv`, `resample_feature_frequency.csv`, `solver_diagnostics.csv`, `resample_solver_diagnostics.csv`, `feature_plan.json`, `targets.json`, `manifest.json`.
- Locked model: `bundle.json` (KM, four single models, two 30-member ensembles, shared fusion/shrinkage weights), `resample_bundles.json` (five separate refits of the same architecture), `final_inner_tuning.csv`, `selected_features.csv`, `feature_frequency.csv`, `solver_diagnostics.csv`, `universe.csv`, `feature_plan.json`, `development_ids.json`, `model_manifest.json`. Ten arms share the same base models; no duplicated serialization for fusion arms.
- AC-ICAM: `external_metrics.csv`, `external_bootstrap.csv`, `external_calibration.csv`, `external_predictions.csv`, `external_survival_grid.npz`, `external_gene_coverage.csv`, `external_pathway_coverage.csv`, `external_feature_coverage.csv`, `targets.json`, `manifest.json`.

## Confirmation gate

TCGA and AC-ICAM have both informed method design. AC-ICAM must remain exploratory even if performance is strong. Before an untouched cohort is evaluated, freeze the protocol, bundle and source hashes; verify independent patients, primary colon adenocarcinoma eligibility, annotation/assay provenance, OS time origin/units/censoring, mapping to the fixed 10,490-gene universe, and adequate coverage. Do not select a new universe, thresholds, weights or calibration from the new cohort's outcomes. A cohort-specific importer/evaluator for the untouched cohort is not included because no such cohort has been specified or verified. The current CLI deliberately only accepts the previously hashed AC-ICAM assay; it cannot be used to certify a different cohort as independent. See the methodology for the validation requirements.
