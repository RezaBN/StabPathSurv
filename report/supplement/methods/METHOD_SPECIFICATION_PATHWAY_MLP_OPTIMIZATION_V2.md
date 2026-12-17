# Method specification: Pathway MLP controlled optimization v2

## 1. Motivation from v1 diagnostics

The v1 historical replication was close to the previous reference (C-index 0.5831 vs 0.5837), while the nested baseline and one-SE-selected model were weaker (0.5567 and 0.5460). The one-SE rule chose 45 pathways in all ten outer folds. Yet the candidate-level inner summaries showed genes_128 had the lowest mean validation NLL, while pathways_135 had the highest mean inner C-index and dynamic AUC. The 45-pathway model was selected because it was simpler and fell within the one-SE-style NLL threshold, not because it led the reported validation metrics.

The v1 inner 3-fold design also fit each candidate on roughly 2/3 of the outer-training fold, unlike the historical single 15% validation holdout (85% fitting). In addition, v1 nested outer refits used a seed rule different from the historical refit, allowing initialization noise to confound the historical-versus-nested comparison. The v1 `val_nll` field also reflected the training function's validation objective including the small gate penalty rather than the unpenalized likelihood alone.

## 2. Cohort and predictors

Use the same processed TCGA-COAD expression/outcome data as the preceding RBN experiments. Retain records with finite positive follow-up and binary event status. No age, sex, stage, primary site, treatment, or other clinical variable is supplied as a model predictor. The pathway feature matrix is built from fold-selected gene expression and the supplied human Reactome GMT.

## 3. Model and candidate space

Retain the original `pathway_mlp` architecture, piecewise-exponential survival objective, AdamW optimizer, batch size, maximum epoch count, patience, time edges, and evaluation horizons. The original configuration is top_k_genes=256, max_pathways=90, hidden_dim=32, dropout=0.25, weight_decay=0.001, learning_rate=0.001. Evaluate the original configuration and 12 one-factor alternatives (genes 128/512; pathways 45/135; hidden 16/48; dropout .15/.40; weight decay 1e-4/1e-2; learning rate 3e-4/3e-3).

## 4. Nested validation

Use the same stratified 5-fold × 2-repeat outer partitions as the prior genomic experiments (seed 2026). For each outer-training partition, construct three repeated stratified random holdouts, each using 85% for inner fitting and 15% for validation. The same three split indices are used for all 13 candidate configurations.

Each inner split independently fits expression filtering, supervised Cox-score gene screening, scaling, pathway membership, and pathway overlap adjacency on the inner-training samples only. Train the Pathway MLP with the original early-stopping training objective (piecewise-exponential NLL plus the existing small pathway-gate penalty). After early stopping, calculate a separate, unpenalized piecewise-exponential validation NLL for model selection. Also calculate validation Harrell C-index, time-dependent AUC, and integrated Brier score where estimable.

Aggregate the three inner holdouts per candidate using the mean of each metric and the median best epoch. Because repeated holdouts overlap, the standard error used by the one-SE heuristic is not an inferential confidence interval.

## 5. Selection policies

Evaluate three prespecified selection rules:

1. **Primary — best NLL:** choose the candidate with minimum mean unpenalized inner validation piecewise-exponential NLL.
2. **Sensitivity — one-SE simplicity:** among candidates within one heuristic SE of the best mean NLL, choose the simpler configuration using the existing complexity ordering.
3. **Sensitivity — best C-index:** choose the candidate with maximum mean inner validation Harrell C-index. This is exploratory because inner validation sets are small and C-index can be noisy.

No candidate is selected using outer test metrics.

## 6. Outer refitting and seed matching

Evaluate five models per outer fold:

- `historical_v1_replication`: original configuration, historical single 15% holdout and historical seed rule.
- `matched_baseline`: original configuration, epoch selected by the three repeated 15% holdouts.
- `best_nll_nested`: primary best-NLL configuration.
- `one_se_nested`: one-SE simplicity configuration.
- `best_cindex_nested`: C-index sensitivity configuration.

For all full outer-training refits, use the same outer-refit seed as the historical v1 replication (`seed + 100*(repeat-1) + fold + 1`). Thus, matched baseline and candidate configurations are compared under matched initialization, with configuration/epoch differences as the intended changes. Fit preprocessing again on the complete outer-training fold and evaluate once on the outer test fold.

## 7. Metrics and analysis

Report Harrell C-index, mean cumulative/dynamic AUC over 1-, 2-, and 3-year horizons, and integrated Brier score. Report mean and SD across the ten outer-fold results descriptively. Compare paired outer-fold differences, but do not compute ordinary paired t-test p-values because repeated folds are dependent and reuse patients across training sets.

The primary optimization comparison is `best_nll_nested` versus `matched_baseline`. The historical replication is a reproducibility check, not a substitute for a matched tuning comparison. The one-SE and C-index selectors are sensitivity analyses.

## 8. Reproducibility and limitations

Save input hashes, code hash, package versions, fold assignments, candidate-level metrics, selection decisions, selected genes/pathways, outer metrics, and patient-level out-of-fold predictions. The runner is restartable and checks fold completeness before skipping.

The candidate grid and protocol were developed after inspecting v1 results on the same cohort. Consequently, v2 results remain exploratory and may be affected by adaptive reuse of the cohort. They cannot serve as independent confirmation. A separate cohort with compatible expression processing and survival definitions is required for external validation.
