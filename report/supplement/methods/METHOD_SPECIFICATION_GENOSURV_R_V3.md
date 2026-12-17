# GenoSurv-R v3: methodological specification

## Primary objective

Predict overall survival from tumor gene-expression measurements alone. Clinical variables are not predictor inputs. Survival time and event status are labels for censoring-aware model training and evaluation.

## Model candidates

### 1. Gene-only MLP

- Training-only expression prevalence/variance filtering.
- Training-only gene standardization.
- Repeated event/censor-stratified subsampling to rank gene-level Cox score stability.
- Compact two-layer gene encoder (64 or 128 selected features; 8 hidden units in the initial candidate grid).

### 2. Pathway-only MLP

- Frozen human Reactome GMT.
- Pathway activities computed from all eligible mapped genes after training-only standardization.
- Pathway activity screening and redundancy pruning use outer/inner training outcomes only.
- Compact two-layer pathway encoder (16 or 32 selected activities; 8 hidden units).

### 3. Dual-view MLP

- Separate gene and pathway encoders.
- Two learned branch gates, initialized at 0.5, followed by a small fusion network.
- Dual-view is accepted by the nested selector only when inner validation negative log-likelihood improves on the best single-view model by more than 0.002.

### 4. Nested selector

- Uses inner-validation negative log-likelihood to select among gene-only, pathway-only and dual-view candidates.
- A parsimony margin is applied before selecting dual-view.
- The selected architecture is refit on the full outer training partition using the median inner-fold best epoch (minimum 5, capped by the maximum epoch setting).

## Survival objective

Use a piecewise-exponential likelihood with fixed intervals (days):

`[0, 90, 180, 365.25, 730.5, 1095.75, 1461, 1826.25, 2556.75, 3652.5, 5000]`.

For subject i and interval k, let lambda_ik be the softplus-transformed model output and y_ik the observed exposure time in that interval. The log-likelihood contribution is:

`event_i * log(lambda_i,event_interval) - sum_k(lambda_ik * y_ik)`.

Censored patients contribute their observed cumulative hazard exposure but no event log-hazard term. The model directly predicts monotone survival curves at 1, 2 and 3 years.

## Validation

- Outer: 5-fold stratified CV × 2 repeats, seed 2026.
- Inner: 3-fold stratified CV inside each outer training fold.
- The same outer fold seed and patient order are used to align with the previous genomic S1 experiment.
- Every outcome-informed gene/pathway selection and every normalization/tuning step is refit within the relevant training partition.
- Outer test patients never enter feature selection, model selection, early stopping or fitting.

## Reporting

Primary: outer-fold Harrell C-index. Secondary: dynamic AUC, integrated Brier, horizon-specific Brier, calibration and survival-probability validity. Report all fold values, mean and standard deviation, worst fold, missing metric reasons, selected hyperparameters and feature/pathway frequencies.

## Go/no-go criteria

Do not claim improvement solely from the largest mean C-index. A candidate should improve matched-fold discrimination consistently, not materially worsen Brier/calibration, and show acceptable fold variability. Any improvement on this already-examined TCGA cohort is developmental. An independent CRC cohort is required for external validation.
