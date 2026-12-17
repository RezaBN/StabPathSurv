---
title: "Supplementary materials"
subtitle: "RBN / StabPathSurv, GenoSurv-R and CASR-Surv — data, methods, diagnostics and reproducibility"
author: "Reza Barzegar Nozari"
date: "3 December 2026"
lang: en-US
---

# Scope and navigation

This companion supplements the cumulative report. It contains aggregate results, extracted fold tables, method specifications, provenance and executable read-only checks. It is not a raw patient-data release, not a new experiment, and not a confirmatory evaluation. Values are retained at the precision in the source files or console output. A blank/NaN is not zero; an unavailable arm or statistic should not be imputed. Source files are named here so that the investigator can trace the original evidence on Nibi or in the supplied archive.

# S1. Evidence ledger

| Evidence ID | Source inspected or available | Supported evidence / scope |
|:--|:--|:--|
| E01 | `StabPathSurv_Nibi.zip`: data audit, processed metadata, model/data/features/train code, default config | Data preparation, sample counts, architecture and survival likelihood; raw quantification not verified |
| E02 | `results.zip`: `cv/metric_summary.csv`, `cv/fold_metrics.csv`, `cv/run_manifest.json`; initial technical audit report | Stage-inclusive CV; two solver failures; prior archive OOF checks |
| E03 | `scenarios3.zip`: three scenario metric summaries/manifests; three-scenario audit report | 150 completed model/fold results; previously recomputed C and audited patient alignment across scenarios |
| E04 | GenoSurv-R v2/v3 method specifications and source patches | GenoSurv designs; historical result means in project history only; raw result CSV not supplied |
| E05 | Pathway MLP optimization v1/v2 specifications; `Pasted text(2).txt` | Optimization protocol and 50 reconstructed v2 outer rows; v1 real result summary unavailable |
| E06 | `Pasted text(3).txt`; epoch stability method specification | Four epoch policies, selected epochs, risk dispersion, historical replication |
| E07 | `Pasted text(4).txt`, `(5).txt`, `(6).txt`, `(7).txt`; locked pathway external patch, prior console discussion | Original lock and deployment constraints; preprocessing and assay-provenance audit; no compatible abundance external score |
| E08 | Transfer v1 method specification; project historical result summaries and prior console audit | Three internal arms, two external rank arms, collapse and KM comparison; raw v1 result arrays unavailable here |
| E09 | `Pasted text(8).txt`; v2 method and test report; subsequent external and complementarity console tables in conversation | Ten internal and nine external arms, stress comparisons, convergence, intervals, complementarity |
| E10 | `Pasted text(10).txt`; v3 method and test report | Full development output, parameters, features, paired internal comparisons and job 29387538 |
| E11 | User console output for job 29390310 | All ten external arms, intervals, calibration, manifest and checksums; patient-level arrays reside on Nibi |
| E12 | User console final audit (nine PASS hash lines, zero curve differences, ten valid curves) | Exact M3=M6 and M7 identity; saved-file validity only |

Project numerical claims in the report are mapped to these evidence IDs by research stage. The references in the main report concern published background, not independent reproduction of our performance. Source snapshots in `methods/` are historical specifications and can contain future-tense or pre-run test limitations; the completed Nibi results supersede only the execution status, not their design. Their presence does not imply all source implementation or data have been fully audited in this report.

# S2. Data dictionary and files

| File | Content | Evidence |
|:--|:--|:--|
| S01_initial_summary.csv | Full initial stage-inclusive archive mean/SD summary | E02 |
| S02_scenarios_summary.csv | All 15 scenario-model means and SDs | E03 |
| S03_optimization_v2_folds.csv | 50 outer rows reconstructed from wrapped console | E05 |
| S04_optimization_v2_summary.csv | Recomputed equal-fold means from S03 | E05 |
| S05_epoch_policy.csv | Four policies and mean risk SD | E06 |
| S06_transfer_v1_summary.csv | Historical clean internal/external results; seed agreement | E08 |
| S07_transfer_v2_internal.csv | 10 clean arm means and diagnostic columns | E09 |
| S08_transfer_v3_internal.csv | 10 clean arm means and diagnostic columns | E10 |
| S09_transfer_v2_external.csv | 9 arms, external C/IBS/skill/stability and intervals | E09 |
| S10_transfer_v3_external.csv | 10 arms, external C/IBS/skill/stability and intervals | E11 |
| S11_transfer_v2_stress.csv | 70 arm/scenario aggregate results | E09 |
| S12_transfer_v3_stress.csv | 70 arm/scenario aggregate results | E10 |
| S13_v3_inner_selected.csv | Outer fold selected penalties and weights (80 rows) | E10 |
| S14_v3_internal_paired.csv | 27 clean primary-minus-comparator contrasts | E10 |
| S15_v3_external_paired.csv | 36 displayed external primary-minus-comparator contrasts | E11 |
| S16_v3_final_gene_frequency.csv | Top 10 M3 selected features and coefficients | E10 |
| S17_v3_calibration.csv | All 30 population-average horizon predictions | E11 |
| S18_genosurv_historical.csv | Eight historical C-index point estimates; no invented uncertainty | E04 |
| source_artifact_sha256.csv | Hashes of accessible source archives, specifications, logs | Local bytes |

For S06–S17, `c` or `harrell_c` is Harrell concordance; `auc` is three-horizon mean AUC; `ibs` is integrated Brier (1–3 years); `skill` is a fraction, multiply by 100 for percent; `risk_sd`, `risk_range` and `abs_risk_change` are probability units; `gain` is IBS(mean only) minus individualized IBS; `rho` is mean conditional refit Spearman, except S06 `seed_rho` denotes initialization agreement. `valid_pairs` in internal summaries is mean per outer fold (maximum 10); `constant` is proportion of near-constant folds. `c_low`/`c_high` and `skill_low`/`skill_high` are external nominal 95% percentile limits. `rho_clean` measures perturbed versus clean risk agreement, not training-refit stability. S15 lists the four metrics printed in the console, not all seven metrics in the original 133-row external bootstrap file. S17 observed KM is the same evaluation estimate for every arm within a horizon.

The `figures/` directory in the LaTeX source bundle supplies eight publication-style raster figures and corresponding vector PDFs. `rebuild_figures.py` uses the packaged aggregate CSVs (and explicitly documented constants) to recreate the plots. No private patient-level values are included. S01–S04 values retain original or reconstructed precision; S06–S17 are rounded to the source report precision and cannot reproduce original patient-level bootstrap draws.

# S3. Complete stage-free scenario performance

| Scenario | Model | C mean | C SD | Mean AUC | IBS |
|:--|:--|--:|--:|--:|--:|
| Clinical | Cox | .566401 | .067548 | .546243 | .138525 |
| Clinical | DeepSurv | .561171 | .067980 | .552428 | .137232 |
| Clinical | RSF | .564030 | .055334 | .559267 | .140149 |
| Genomic | Adaptive GNN | .550204 | .072637 | .560241 | .135928 |
| Genomic | Cox | .557505 | .078461 | .565904 | .146343 |
| Genomic | DeepSurv | .561695 | .092582 | .570127 | .137600 |
| Genomic | Fixed GNN | .549204 | .071791 | .559056 | .135645 |
| Genomic | Pathway MLP | .583743 | .094984 | .597347 | .138551 |
| Genomic | RSF | .559712 | .098149 | .573467 | .143712 |
| Multimodal | Adaptive GNN | .584319 | .085578 | .596742 | .138379 |
| Multimodal | Cox | .579110 | .080893 | .579655 | .147079 |
| Multimodal | DeepSurv | .577193 | .082577 | .589203 | .138415 |
| Multimodal | Fixed GNN | .579131 | .083254 | .593005 | .138205 |
| Multimodal | Pathway MLP | .583365 | .078439 | .592328 | .139429 |
| Multimodal | RSF | .575440 | .099074 | .590506 | .142080 |

All models completed ten folds. SD is a descriptive fold SD, not a standard error or independent confidence interval. The paired genomic-to-multimodal C increases were approximately 0.0216 for Cox, 0.0157 for RSF, 0.0155 for DeepSurv, −0.0004 for Pathway MLP, 0.0299 for fixed GNN and 0.0341 for adaptive GNN. The original stage-inclusive experiment is not pooled here; S01 contains its separate data.

# S4. Historical technical and scientific challenges

The processed cohort originally had 458 expression patients, 455 valid survival records and 21 zero-time exclusions. The three-scenario study used stage-free covariates; raw clinical labels outside colon sites and missingness were retained as audit issues. The initial Cox convergence failures and duplicate Torch/Triton registrations were not silently treated as valid results. Logs report recovery to a working virtual environment and passing tests. Later execution used explicit `PYTHONPATH`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, and `OPENBLAS_NUM_THREADS`; real model fitting was done on Nibi. The original pathway lock used five seeds with a fixed ten-epoch budget. Two barriers, 62.89% symbol coverage and extreme standardized shift, prevented an incompatible abundance-based external run. The rank universe was then defined from annotation availability only. No raw controlled-access human RNA-seq data have been redistributed here.

# S5. V3 inner selection and conditional stability

| Outer fold | Original gene λ | Original multi λ | Calibrated gene λ | Calibrated multi λ | Bagged gene λ | Bagged multi λ | w | alpha |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| R1F1 | 1 | .1 | 30 | 30 | 30 | 30 | .75 | 1 |
| R1F2 | 10 | 10 | 30 | 30 | 30 | 30 | 1 | 1 |
| R1F3 | 10 | .1 | 10 | 1 | 10 | 10 | 1 | .75 |
| R1F4 | .1 | .1 | .1 | .1 | 3 | .1 | .75 | .25 |
| R1F5 | 10 | 1 | 30 | 10 | 30 | 10 | .25 | 1 |
| R2F1 | 10 | .1 | 100 | 3 | 100 | 100 | 1 | 1 |
| R2F2 | .1 | 10 | .1 | 100 | .1 | 10 | .50 | .75 |
| R2F3 | 1 | .1 | 3 | .1 | 30 | .1 | .75 | 1 |
| R2F4 | 1 | .1 | 3 | .1 | .1 | .1 | 1 | 0 |
| R2F5 | 10 | 10 | 10 | 10 | 10 | 30 | 1 | 1 |
| Final full fit | 10 | 10 | 30 | 30 | 30 | 30 | 1 | .75 |

All parameters are selected within the matching training partition. Final weights are not averages of outer weights. R2F4 constant risk makes all ten of its stability correlations undefined; the mean M7 internal valid pair count is 9.0 per fold. B0 naturally has undefined patient ranks. Refit stability in v3 is conditional on the selected weights and penalties, not repeated tuning. Five independent 80% subsamples each produce a new full 30-member ensemble per branch.

# S6. Full external v3 nominal intervals

| Arm | C [95% interval] | Brier skill % [95% interval] |
|:--|:--|:--|
| B0 | .500000 [.500000, .500000] | 0 [0, 0] |
| B1 | .608874 [.559951, .656925] | 2.6358 [−.3473, 5.9800] |
| B2 | .605983 [.558547, .656912] | 2.3738 [.6304, 4.2426] |
| M1 | .606496 [.559025, .654526] | 2.0038 [.4495, 3.7624] |
| M2 | .605767 [.557109, .656161] | 1.2230 [.4589, 2.0293] |
| M3 | .593336 [.545688, .643462] | 2.0221 [.5192, 3.7921] |
| M4 | .595444 [.547544, .645682] | 1.5739 [.6843, 2.4572] |
| M5 | .595093 [.547381, .643154] | 1.8771 [.7380, 3.1549] |
| M6 | .593336 [.545688, .643462] | 2.0221 [.5192, 3.7921] |
| M7 | .593336 [.545688, .643462] | 1.6389 [.4979, 2.9733] |

All reported metric draws had 1,000 valid replicates. The paired patient bootstrap uses the same resampled patients for all arms and recomputes evaluation censoring weights. The intervals condition on the trained model and do not account for development selection or multiplicity. M3/M6 equality is exact; M7 is an affine transformation of their horizon-specific risk. The equal ranking intervals are expected and not separate corroboration.

# S7. Selected internal perturbation results

| Scenario | B1 C | M3 C | M7 C | B1 IBS | M3 IBS | M7 IBS |
|:--|--:|--:|--:|--:|--:|--:|
| Clean | .580660 | .598932 | .569905 | .151114 | .143308 | .143738 |
| Monotone scale | .580660 | .598932 | .569905 | .151114 | .143308 | .143738 |
| Gene-specific shift | .580077 | .599499 | .572116 | .268537 | .164217 | .152420 |
| Random missing 10% | .573957 | .597074 | .568582 | .150749 | .142718 | .143295 |
| Random missing 20% | .574389 | .599549 | .569619 | .146008 | .141855 | .142927 |
| Random missing 35% | .555271 | .595090 | .566165 | .147726 | .142103 | .142604 |
| Low-abundance missing 20% | .576400 | .596299 | .564186 | .172344 | .145934 | .143905 |

The complete matched stress matrix is in S11 and S12. Missing-gene simulations are assay-wide, use fixed deterministic masks on held-out patients, and do not substitute for actual cross-platform missingness. Near-constant or smaller-amplitude forecasts may show lower probability changes for mechanical reasons; assess discrimination and individualization concurrently. The stress tests did not select the model or tune any parameter.

# S8. Final feature-selection diagnostics

| Ensembl ID | Count / 30 | Mean standardized coefficient | Positive fraction |
|:--|--:|--:|--:|
| ENSG00000075043 | 17 | .012840 | 1 |
| ENSG00000114738 | 15 | −.014317 | 0 |
| ENSG00000143847 | 14 | .012735 | 1 |
| ENSG00000081479 | 13 | .013625 | 1 |
| ENSG00000150768 | 13 | −.012301 | 0 |
| ENSG00000174564 | 13 | .013207 | 1 |
| ENSG00000006007 | 12 | −.011812 | 0 |
| ENSG00000128011 | 12 | .011525 | 1 |
| ENSG00000163909 | 12 | .011616 | 1 |
| ENSG00000160282 | 11 | .012542 | 1 |

The counts refer to the final M3 gene branch, not the ten outer folds or independent samples. Gene names should be mapped using the frozen annotation and verified historical crosswalk. The highest frequency is only 56.7%; no feature was selected in all 30 members. The 30 members share a development cohort and cannot be considered independent replication. The conditional coefficient mean is not a marginal hazard ratio, and a pathway-label association cannot be interpreted as a mechanism without biological validation. The final M7 has no contribution from M4.

# S9. Reproducibility and run ledger

| Run / test | Job or evidence | Outcome |
|:--|:--|:--|
| Epoch policy | 27149818 | Completed, 4:37 |
| Original locked pathway fit | 27280578 (lock log) | Historical locked candidate; incompatible abundance transfer |
| V1 CV | 29380818 | Completed, 3:39, ~1.03 GiB |
| V1 external | 29382602 | Completed, 22 s |
| V2 CV and lock | 29384981 | Completed, 2:14, 1,264,544 KiB |
| V2 external | 29385130 | Completed, 40 s, 846,992 KiB |
| V3 Nibi tests | console output | 5 specific / 18 combined passed |
| V3 CV and lock | 29387538 | Completed, 12:23, 1,102,448 KiB |
| V3 external | 29390310 | Completed, 27 s, 530,164 KiB |
| V3 final audit | console E12 | 9/9 files, 10/10 curves, exact identities |

Earlier local synthetic tests: v2 five specific tests and 13 combined passed; v3 five specific and 18 combined passed. Full-default synthetic protocols exercised 700 fold/scenario records and 1,000 bootstrap draws, including locking and tamper refusal. Reduced real-size compatibility tests used sampled gene universes and artificial pathways, not actual scientific results. The copied technical test reports retain details and their originally stated limitations. Actual Nibi v3 convergence: 640/640 outer iterative Cox and 3,200/3,200 conditional refit Cox; the closed-form baseline N/A flags are not failures.

## Key frozen data and model identifiers

The following hashes are copied from reported manifests; the external result hash ledger below was verified by the user's final Nibi audit, not rehashed locally. The source-artifact CSV separately identifies accessible report-input bytes. Distinct file types and hashes must not be conflated.

**TCGA processed expression SHA-256**

```text
451d0268075ae3ae5ad19ad9db461ca0490f710aa597abbec60833cf3cb4a806
```

**Reactome GMT SHA-256**

```text
a9feaa3ae9bbb746422cba77a669813de627fb15b7d7478b67c8d57020ec26ae
```

**Shared universe SHA-256**

```text
7af6794c8fefbb254ec84cece0657eccf58d788198d87c0bffa1b62bb98e52e7
```

**AC-ICAM expression**

```text
bc1c5bd8aa4f620cad073f2c32470a67eff48786fa5d53312d1b3122cb958f4e8
```

**AC-ICAM patient file**

```text
fff0d22e420c78f9a83cfa12fe991e6e0a1b9f62e3277b86f56978795824b9cc
```

**AC-ICAM sample file**

```text
595d6b229847404976362bdab4eb2112c47ee4f9cdb18db366bc9dd043231d92
```

**V2 locked model manifest reported hash**

```text
35d1a4fca353927358acfde378db8398e6132d962854644d7c6e31db63aa0488
```

**V3 locked model manifest reported hash**

```text
60475ed1928a584959067e077a6bc06820d5b31fe814e5e3edf239c11c488152
```


The accompanying JSON hash ledger and Python verifier contain the full nine-file external result ledger and the read-only verification script. These hashes certify consistency with the reported manifest only; they cannot certify raw patient identity, endpoint compatibility, clinical correctness or model utility.

## Nibi commands (read-only reporting; do not overwrite experiments)

```bash
# Run from the RBN project root.
source .venv/bin/activate
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python scripts/summarize_pathway_transfer_v3.py
python scripts/summarize_pathway_transfer_v3.py --external
sacct -j 29387538,29390310 --format=JobID,State,ExitCode,Elapsed,MaxRSS
# Keep the verifier and its JSON ledger in the same directory.
python report/supplement/verify_v3_external.py results/pathway_transfer_v3
```

The final verifier reproduces the submitted audit and adds shape/unique-ID/grid checks; the added checks have not been executed against Nibi files in this report workspace. To compute new matched internal contrasts without altering the primary analysis, use `paired_cv_audit.py` with the original v3 fold CSV; it reproduces the approximate corrected repeated-CV rule and labels these analyses post hoc. The script requires the actual Nibi file (not packaged aggregate summaries). It does not run models or use external outcomes to choose weights.

# S10. Pre-confirmation checklist

| Domain | Required before new outcomes are examined |
|:--|:--|
| Study role | Declare new cohort untouched; M3 new primary; B1, B2, M7, B0 comparators |
| Provenance | Establish cohort origin, eligibility, patient independence and accession/license |
| Endpoint | OS definition, common time origin, event/censoring, units, baseline specimen timing |
| Data integrity | One eligible tumor row per patient, unambiguous joins, duplicate/zero-day policy |
| Assay mapping | Frozen Ensembl universe, verified historical crosswalk, transparent probe rules |
| Coverage | Predeclared thresholds; no outcome-dependent exceptions; report rejected cohorts |
| Sample size | Precision-based calculation for C, calibration and survival prediction error |
| Model freeze | Exact JSON bundle, preprocessor, source, environment and universe hashes |
| Evaluation | C, horizon AUC, IPCW IBS, skill, paired C/IBS, calibration and stability |
| Uncertainty | Paired patient bootstrap; report support and conditional nature of intervals |
| Clinical utility | Separate future comparison with verified clinical predictors and net benefit |
| Reporting | Preserve null/negative findings; report protocol deviations and missing data |

Do not label AC-ICAM confirmatory. No new cohort has been evaluated for this report. If the untouched cohort cannot meet the frozen representation's coverage and endpoint conditions, record incompatibility rather than change the model and claim independent confirmation.
