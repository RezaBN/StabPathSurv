# GenoSurv-R: research-method specification and validation decision rules

## Priority and falsifiable hypothesis

**Primary endpoint:** predict overall survival using **tumor gene-expression measurements alone**. Clinical variables are outside the model inputs and are reserved for a later, separately matched incremental-value analysis.

**Hypothesis:** a stable, strongly regularized genomic pipeline will provide more reliable survival discrimination and calibration than the previous genomic Pathway MLP benchmark (10-fold repeated-CV mean C=0.583743). Improvement is a *hypothesis*, not an expected guarantee.

## Two biologically complementary views

### Branch A: stable individual-gene signal

1. Within each fitting partition, filter genes by nonmissing expression, prevalence (TPM≥1 in ≥10%), and variance.
2. Standardize each eligible gene using training-patient moments only.
3. Subsample training patients **without replacement**, stratifying observed events and censored patients (default eight draws, 80% each stratum).
4. In each subsample, calculate a univariate Cox score statistic for every eligible gene; record how frequently a gene ranks among the top 256 absolute score statistics. **This is a rank-stability heuristic, not formal Meinshausen–Bühlmann error-controlled stability selection.**
5. Prefer genes repeatedly ranked highly, breaking ties by the training-set absolute score. Fit an L2-penalized Cox proportional-hazards model on 32, 64 or 128 selected genes.

### Branch B: biology-informed pathway signal

1. Use a frozen, versioned **human Reactome GMT** to map all eligible expressed genes to gene sets.
2. Compute the mean training-standardized expression for each pathway with 8–250 eligible genes.
3. Standardize each activity using training-patient moments only.
4. Rank activities by univariate Cox score; remove near-redundant pathways (absolute train correlation >0.94).
5. Fit L2-penalized Cox on 16, 32 or 64 pathway activities.

These are complementary: branch A can capture individual gene associations; branch B can retain coordinated expression signals that are lost when pathways are built from only the top 256 outcome-selected genes.

### Fixed ensemble and nested decision

- Standardize *each branch's fitted risk score* to the respective training sample mean/SD and average 50:50.
- Estimate the 1D ensemble risk scale with a separately penalized Cox fit, using outer-training outcomes only; obtain a Breslow baseline cumulative hazard from outer-training cases only.
- Inner 3-fold stratified CV selects branch-specific feature counts, L2 penalties (0.03, 0.3, 3) and whether to use the branch A/B or fixed blend. All preprocessing is recomputed within every inner-training fold.
- If an inner-C-index improvement is within 0.01, choose the prespecified simpler regularized candidate. Prefer the blend when within 0.01 of the best inner candidate.

## Evaluation (fixed before running the next experiment)

1. **Primary summary:** mean held-out Harrell C-index across the same *5 folds × 2 repetitions* as S1 (reports the ten fold scores and their distribution). The previous genomic Pathway MLP at 0.583743 is the reference, but it is already known and informed development.
2. **Secondary:** Uno IPCW C-index if supported; time-dependent AUC at 1, 2, 3 years; integrated Brier score and 1/2/3-year Brier (lower better). Do **not** present results where follow-up makes IPCW ill-posed; show censoring and metric error reasons.
3. **Robustness:** selected gene and pathway frequencies across outer folds; worst-fold C-index; between-fold dispersion; hyperparameter stability; runtime (new logs include per-fold tuning and outer-fit seconds); convergence flags.
4. **Formal uncertainty:** use patient-level paired bootstrap or external validation that respects repeated observations/model selection; do *not* perform naive t-tests treating overlapping CV folds as independent. Keep all models' held-out predictions.
5. **Biological audits:** explicitly record long noncoding RNA/pseudogene signatures and their annotation, sample type `01`, patient mapping and specimen timing. Confirm assay platform alignment on an external cohort before generalization claims.
6. **Downstream clinical value (secondary only):** once genomic development is frozen, compare genomic-only vs genomic + pre-baseline verified clinical features using the *same* resampling design and preprocessing boundary; quantify incremental C/AUC/Brier and calibration. Do not let clinical inputs leak into primary feature learning.

## Go/no-go criteria

Proceed to an independently evaluated genomic-only signature only if the nested-selector or fixed ensemble improves the previous best genomic-only model **consistently** across matched folds (not just the mean), does not materially worsen Brier/calibration, and gene/pathway stability is acceptable. If results are close or worse, prefer the simpler model and investigate whether survival signal is weak at the current sample size.

Any positive result on this already-examined TCGA cohort is developmental. An independent CRC expression cohort is needed to support reproducibility/generalization claims. Report according to TRIPOD+AI where applicable and follow applicable institutional data-use controls.

## Status and dependencies

- **Implemented and synthetic-data tested:** CPU-only nested Cox models, stability ranking, Reactome pathway mapping, 50/50 ensemble, nested selector, patient-level OOF predictions, restart safety, independent comparison script.
- **Not yet executed here:** the complete 434-patient 5×2 experiment with the true human Reactome GMT. The provided local project did not contain the GMT; the GMT is on the user's Nibi RBN installation. No new measured C-index is claimed.
- **Not supplied:** external validation cohort and assay/batch metadata, which are required for strong claims of generalizability and batch robustness.
