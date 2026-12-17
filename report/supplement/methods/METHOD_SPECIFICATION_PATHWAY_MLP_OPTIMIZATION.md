# Method specification: controlled optimization of genomic-only Pathway MLP

## 1. Research question

Can the original genomic-only Pathway MLP be improved through controlled changes to feature counts and regularization while preserving its biological pathway representation and maintaining leakage-safe survival validation?

Clinical covariates are excluded from every predictor matrix. Expression is the only predictor modality. Survival time and event status are outcomes used for supervised screening, survival-loss calculation, and evaluation.

## 2. Fixed reference method

The reference is the `pathway_mlp` model from the RBN three-scenario genomic experiment (5-fold × 2 repeats; 434 patients; 95 events; seed 2026). It uses:

- log2(TPM + 1) expression;
- training-fold expression prevalence filtering (TPM > 1 in at least 10% of training patients);
- gene-wise standardization using training-fold means and standard deviations;
- a Breslow-score-based Cox screening statistic fitted on the training partition;
- top 256 screened genes;
- Reactome pathways with at least 3 selected-gene overlaps, retaining up to 90 pathways;
- pathway activity as the mean standardized expression of selected member genes;
- a shared pathway scalar encoder, pathway gates, attention pooling, and a compact hazard head;
- hidden dimension 32, dropout 0.25, learning rate 0.001, AdamW weight decay 0.001, batch size 32;
- piecewise-exponential negative log-likelihood, up to 90 epochs, patience 15.

Historical genomic-only reference: mean Harrell C-index 0.583743, mean dynamic AUC 0.597347, integrated Brier score 0.138551. These are descriptive values from the prior experiment, not an independent test estimate.

## 3. One-factor-at-a-time candidate set

Baseline configuration:

`top_k_genes=256; max_pathways=90; hidden_dim=32; dropout=0.25; weight_decay=0.001; learning_rate=0.001`.

Twelve variants change one parameter only:

- genes: 128, 512;
- pathways: 45, 135;
- hidden dimension: 16, 48;
- dropout: 0.15, 0.40;
- weight decay: 0.0001, 0.01;
- learning rate: 0.0003, 0.003.

All other data filters, pathway overlap rules, graph annotations, loss, batch size, maximum epochs, patience, time edges, and horizons remain fixed.

## 4. Nested selection

For each of the 10 outer splits:

1. Recreate the outer training/test split using the same stratified seed schedule as the genomic scenario.
2. Create 3 stratified inner folds using only outer-training patients.
3. For each candidate and each inner fold, refit all expression filtering, gene screening, scaling, and pathway construction on inner-training patients only.
4. Train the candidate with early stopping on that inner validation fold.
5. Record validation piecewise-exponential NLL, validation C-index, dynamic AUC, integrated Brier score, and selected epoch.
6. Select a candidate by the one-SE-style rule on mean inner-validation NLL. If several candidates are within the threshold, prefer fewer pathways, smaller hidden dimension, fewer screened genes, higher dropout, and stronger weight decay.
7. Refit the selected model on all outer-training patients for the median selected epoch count and evaluate once on the untouched outer test fold.

The inner-fold standard error is used only as a simplicity heuristic because inner training sets overlap. It must not be interpreted as a formal inferential interval.

## 5. Comparators

Three outer-evaluated models are saved:

- `historical_v1_replication`: original 15% inner holdout, original parameters, original seed rule; reproducibility check against the prior v1 result.
- `nested_baseline`: original parameters selected/refit using the new 3-fold inner protocol.
- `optimized_nested`: one-SE-selected candidate, using the same inner folds.

The main optimization contrast is `optimized_nested` minus `nested_baseline`. `historical_v1_replication` checks whether the historical result is reproducible under the current software and data files.

## 6. Metrics

- Harrell C-index: discrimination.
- Time-dependent AUC at 1, 2, and 3 years and mean dynamic AUC: time-dependent discrimination.
- Brier score at 1, 2, and 3 years and integrated Brier score: probabilistic prediction error (lower is better).
- Selected epoch, inner validation NLL, selected configuration, and feature/pathway lists: model-selection diagnostics.

Survival probabilities must be finite, in [0,1], and non-increasing across horizons.

## 7. Statistical interpretation

The 10 fold scores are correlated because training sets overlap and each patient is tested twice across repeats. Paired fold differences are descriptive only; ordinary t-tests over the 10 folds are not valid patient-level inference. Any final performance claim requires an independent external cohort, or a prespecified untouched test set not used during development.

## 8. Expected scientific outcomes

This experiment can identify whether the baseline is sensitive to feature count, pathway count, model width, dropout, weight decay, or learning rate. It can also reveal whether a simpler configuration performs similarly to a more complex one. It does not assume that any candidate will outperform the baseline.
