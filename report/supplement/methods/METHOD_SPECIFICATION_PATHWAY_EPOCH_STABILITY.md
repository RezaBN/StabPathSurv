# Method specification — Pathway MLP epoch-and-initialization stability

## Scientific status

Exploratory model development on the same TCGA-COAD cohort previously used to develop/select genomic-only models. Any model comparisons are descriptive and potentially optimistic because many architecture and epoch decisions have already been examined. Independent external validation has **not** been performed.

## Data / eligibility

- Input expression array: `data/processed/coad_patient_expression.npz` (expected TCGA-COAD genomic expression with aligned patient IDs and gene symbols).
- Outcome file: `data/processed/coad_patient_clinical.csv`, used **only** for follow-up (`time_days`), observed event (`event`) and patient IDs; age, sex, stage, location and treatment are **not model inputs**.
- Primary exclusions: non-finite or nonpositive survival time, missing/invalid event; require unique patient IDs and finite expression.
- Pathway annotations: existing `data/pathways/ReactomePathways.gmt`; do not replace with synthetic annotations in the actual experiment.
- Original pathway configuration: 256 Cox-score-screened expression genes, 90 Reactome pathways, hidden width 32, dropout 0.25, AdamW lr 0.001, weight decay 0.001, minibatch 32.
- Likelihood: censored piecewise-exponential negative log-likelihood over established time edges; risk for C-index = `1 − S(1095.75 days)`; reported survival horizons: 365.25, 730.5, 1095.75 days.

## Outer repeated validation / leakage safeguards

- Outer: `StratifiedKFold(n_splits=5, shuffle=True, random_state=2026+repeat-1)`, repeats = 2, 10 matched outer evaluations. Same patient assignments as Optimization v2.
- Every supervised gene-screening step and pathway/scaling fit uses only allowed training observations in its context. Inner validation and outer test are transformed with a preprocessor fitted without their labels.
- Outer test outcomes **never influence** epoch choice, survival-risk-guard choices or seed ensemble weights. Audit outer-test labels are evaluated only *after* the audit checkpoints have been declared.
- All initialization seeds determined by formula, not selected by outer validation.

## A. Diagnostic checkpoint study

Two already-seen outer fold positions: R1F3 (extreme-risk/IBS issue) and R1F5 (nearly flat, inverted ranks), primarily to understand failure mechanisms. Fit each fold's preprocessor on full outer training. Train five initializations (`seed=2026+(repeat−1)*100+fold+1+1000*k`, `k=0..4`) for 30 epochs, collecting checkpoints 1,3,5,7,8,10,14,15,20,21,30.

For each epoch and seed, record:

1. `raw` current epoch weights.
2. `train_best_so_far`: weights with lowest penalized **full-training** objective so far, using historical improvement tolerance 1e-4. This reproduces how the original final refitting function returned its model for a requested number of epochs.

Outcome diagnostics on the outer test: Harrell concordance, IPCW dynamic AUC and IBS where available, risk-score SD, IQR, quantiles, fraction of risks above 0.95, pairwise inter-seed Spearman correlations, and correlations with prior v2 predictions if compatible.

The diagnostic checkpoint curves will be evaluated **descriptively only**; the full-CV policy below is pre-specified independently of the resulting audit curves.

## B. Train-only epoch policy and ensemble

On each outer training set, make three independent (overlapping) stratified random holdouts, 85% train / 15% validation, random state `2026 + 10000*repeat+fold`. For each inner holdout, train five initialization seeds (`seed=2026+100000*repeat+10000*fold+100*inner+1000*k`) for epochs 1..30.

At each epoch, obtain `train_best_so_far` checkpoint (as defined above) and calculate **unpenalized** validation negative log-likelihood, as well as 3y mortality-risk dispersion and descriptive C-index. This yields 15 training-only likelihood measurements per candidate epoch, each using its own split-specific feature preprocessing.

The primary `train_nll_ensemble` policy minimizes **mean validation NLL** across the 15 inner runs, with earliest epoch as deterministic tie-breaker. Refit all five outer seeds with the outer-training-specific feature preprocessor, and choose their `train_best_so_far` checkpoints for the selected epoch. Average **survival probabilities** at each horizon, preserving [0,1] range and monotonicity; compute ensemble 3y risk as `1 − ensemble S(3y)`. Uniform weights; no outer-test tuning.

Comparator `train_nll_single` is seed index 0 using the identical selected NLL epoch. Comparator `fixed_epoch_ensemble` trains a five-seed ensemble at the predeclared epoch budget 10 (not tuned on test folds).

Secondary heuristic `train_guarded_ensemble`: among epochs within 0.01 mean validation NLL of the primary winner, require median inner-validation 3y risk SD >= 0.01 and mean fraction of 3y risks above 0.95 <= 0.05. Select lowest NLL satisfying the gate. If none, fall back to primary selection and set `guard_fallback=True`. This is **not** a validated calibration constraint; thresholds are post-hoc motivated by existing development findings. It is a sensitivity analysis, not a confirmatory improvement strategy.

## Estimation / metrics

- Harrell concordance: 3y risk score `1 − S(3y)` and observed censored follow-up.
- Time-dependent AUC: IPCW cumulative/dynamic AUC at 1, 2 and 3 years using the outer-training censoring distribution, where `scikit-survival` permits it.
- Integrated Brier score: IPCW integrated error across 1–3 years, lower better.
- Stability: within-fold distribution of C-index across initializations, risk SD and extreme-risk prevalence, Spearman seed-to-seed risk-score correlations, and epoch effects.
- Paired fold deltas are **descriptive**; 5×2 repeated CV partitions are correlated and cannot be treated as ten independent samples.
- Differences between the existing historical v2 replication and new policies are secondary exploratory comparisons. Selection based on any outer-test metric would invalidate the nested interpretation.

## Reproducibility

- Separate output directory `results/pathway_epoch_stability/`, immutable manifest containing dataset/outcome/Reactome/code SHA256 hashes, seeds, fold assignment hashes and policy thresholds.
- Checkpoint training follows the original `GraphSurvivalNet(mode='pathway_mlp')`, PyTorch global seeding, AdamW minibatches, gradient clipping, gate-penalized full-training objective and the 1e-4 best-state tolerance.
- Test `test_train_best_checkpoint_reproduces_historical_train_graph_model` asserts that new `train_best_so_far` output agrees with the original final-fitting implementation for equal epoch budget and seed.
- On restart, fully completed folds are skipped, incomplete folds rebuilt. CSV writes are atomic, and conflicting manifests error rather than contaminate results.
- Prior scripts and results are not overwritten.

## Scientific cautions

- A low risk-score SD can make concordance highly sensitive to small score differences; negative Spearman is evidence of rank inversion, not automatically a risk-direction coding bug.
- A high 3y risk may be valid for high-risk patients. Poor Brier score and overconfident predictions require calibration analysis, not automatic clipping to [a,b].
- Uniform probability averaging may reduce initialization variance but does not guarantee higher concordance or correct censoring calibration.
- The historical reference is reproducible in previous runs but still only internally assessed. New external data are needed for publication-level independent validation.
