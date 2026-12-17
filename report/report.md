---
title: "Robust transcriptomic survival prediction across cohorts"
subtitle: "RBN / StabPathSurv, GenoSurv-R and CASR-Surv: cumulative research and technical report"
author: "Reza Barzegar Nozari"
date: "3 December 2026"
lang: en-US
---

**Research status:** Development and exploratory cross-cohort evaluation completed; untouched external confirmation pending. This is a retrospective project report, not a claim of clinical readiness or a completed confirmatory manuscript.

# Executive summary

The project began with a practical question: can gene expression predict survival in colon adenocarcinoma when the number of patients is small relative to the number of measured genes and most observations are censored? It evolved from biological pathway neural networks into a controlled investigation of representation portability, survival probability estimation, and training-data stability. The main scientific objective is gene-expression-only overall survival (OS) prediction. Clinical and multimodal experiments are retained as informative comparisons, not incorporated into the primary molecular predictor.

The development cohort comprises 434 TCGA-COAD patients with positive recorded survival time, 95 observed deaths and 40,968 expression features before screening. Early experiments identified a strong stage-inclusive clinical Cox reference (C = 0.7094 over nine successful folds), while a separately conducted stage-free three-scenario study found the best genomic-only discrimination with a pathway MLP (C = 0.5837). Neither graph adaptation, dual-view neural learning, nor controlled hyperparameter optimization convincingly improved on that reference. A five-seed, ten-epoch pathway ensemble was frozen, but its intended external deployment was blocked by incompatible expression scales and incomplete feature mapping. This was an important safety result: a technically trained model is not necessarily a transferable model.

The later transfer series restricted the representation to a fixed 10,490-gene universe shared by TCGA, AC-ICAM and Reactome annotation. Transfer v1 established common monotone scale invariance but produced nearly constant external risks (C = 0.4755; Brier skill +0.105%). Transfer v2 introduced rank genes, pathway activities, gene-order pairs, and pathway contrasts with penalized Cox learning. Its prespecified primary multi-view model recovered exploratory external discrimination (C = 0.6060; 95% bootstrap interval 0.5585–0.6569) and positive Brier skill (+2.374%), but internal discrimination and training-data stability remained weak. A simpler rank gene Ridge-Cox comparator achieved the strongest numerical external C = 0.6089.

Transfer v3, named Calibration-Aware Stable Rank Survival Learning (CASR-Surv), examined whether calibration-aware regularization, patient bootstrap aggregation, survival-curve fusion and shrinkage toward a training Kaplan–Meier curve improve these properties. Its bagged gene comparator achieved the highest internal genomic C-index in the recorded experiments (0.598932), an external C-index of 0.593336 and external conditional resampling Spearman correlation of 0.811570, versus 0.711339 for the original rank gene reference. Its external Brier skill was +2.022%, nominal 95% interval +0.519% to +3.792%. Its C-index deterioration under 35% simulated random gene omission was 0.003842 versus 0.025389 for the original rank gene model. The complete v3 primary model did not meet its prespecified main thresholds. It chose a gene-only fusion weight of 1 and 25% population shrinkage, and the added shrinkage worsened external integrated Brier score relative to the unshrunk ensemble. This negative finding is integral to the report.

**Decision at the end of the development phase.** Preserve every locked experiment, including unsuccessful arms. For a new, separately prespecified study, prioritize v3 M3 (bagged rank gene Cox), v3 B1 (original v2 B3 rank gene Cox), v3 B2 (original v2 M5 biological multi-view Cox), v3 M7 (the historical v3 primary), and a training Kaplan–Meier baseline. Do not select or refit based on the next cohort's outcomes. AC-ICAM is an exploratory evaluation cohort because its earlier results informed later designs. A genuinely untouched cohort, verified endpoints, mapping and independence are essential before asserting generalizability.

![Research trajectory: each change addresses a specific observed limitation; the last stage is pending.](figures/F01_roadmap.png){width=95%}

# Introduction and literature foundation

## Clinical motivation and research problem

Colon cancer is molecularly heterogeneous. The TCGA consortium's molecular characterization of colon and rectal cancer documented diverse genomic alterations and molecular patterns [1]. The consensus molecular subtype (CMS) framework further established transcriptomic heterogeneity, including immune, canonical, metabolic and mesenchymal subtypes [2]. The AC-ICAM atlas integrates expression, tumor, immune and microbiome measurements from primary colon cancer [3]. These studies motivate transcriptomic prognosis, but a molecular taxonomy, differential expression result, or predictive association is not equivalent to accurate individualized survival forecasting. A model must predict for a patient whose measurement and follow-up process may differ from the development setting.

The initial problem was sometimes framed as classifying patients as alive or dead. That framing discards follow-up time: a patient alive at a short last contact has not necessarily survived three years, and a patient observed for ten years has a very different amount of information. Right-censored time-to-event learning instead uses both time and status. It estimates a risk ordering and/or survival function conditional on the predictor profile. Here OS includes death from any cause, not disease-specific death or recurrence. Treatment effects, counterfactual survival and causal biomarkers are not the estimands.

Gene-expression-only prediction is deliberately harder than prediction with stage, age, comorbidity and treatment information. It addresses whether molecular measurements can provide prognostic information on their own and whether this information survives technical changes across laboratories. A later clinical incremental-value study is distinct; performance of the stage-inclusive model is not a fair direct genomic-only benchmark. The current model is research software, not an individual clinical decision aid.

## Statistical and machine-learning foundations

Kaplan–Meier estimation [4] provides a nonparametric survival curve without covariates. Cox proportional hazards regression [5] relates covariates to relative hazard and allows a training-derived baseline hazard to convert scores into probabilities. Penalized Cox models are compelling in high-dimensional settings because regularization controls coefficient magnitude, and elastic-net penalties can additionally induce sparsity. Harrell and colleagues [6] emphasize overfitting, validation and assumptions in prognostic modeling. With only 95 events, even a compact genomic model can be unstable when it screens tens of thousands of correlated predictors.

Random survival forests [7] extend ensembles of trees to censored outcomes and provide nonlinear survival estimates. DeepSurv [8] replaces the linear Cox score with a neural function; the potential gain is nonlinear representation, not automatic calibration or generalization. Piecewise-exponential models take a different route, learning nonnegative hazard rates in time intervals and predicting survival curves directly. These are suitable alternatives when proportional hazards is restrictive, but their flexibility adds estimation burden. The project's graph and pathway neural networks combine this likelihood with biological feature engineering. Other proposed literature comparators (e.g., CoxBoost, MTLR, Cox-nnet, SurvivalNet and pathway-aware convolutional models) were considered but not all implemented as matched benchmarks. No state-of-the-art claim can be made against them.

## Biological priors and relative expression

Reactome provides curated knowledge of molecular processes and reactions [9]. Pathway aggregation can reduce dimensions and expose coordinated patterns, yet equal-weight activity scores may mix genes with opposing associations, overlapping pathways are redundant, and a pathway name does not prove a specific active biological mechanism. The original graph model used prior overlap structure plus adaptive attention, while later models contrasted pathway activities and sampled within-pathway gene pairs. These priors are representations, not causal regulatory networks. An activity score derived from bulk tumor data may reflect cell composition, stromal content or assay bias as well as intracellular biology.

Relative-expression analysis is well established: top-scoring-pair methods use within-sample orderings rather than absolute intensities [10], and single-sample gene-set scoring methods such as singscore use within-sample ranks [11]. These ideas motivate the transfer representation. In contrast with cross-cohort normalization, a patient-local rank transform does not require estimating the distribution of the target cohort. It is invariant to a common strictly increasing transformation when ties and the observed feature universe are preserved. It is not invariant to gene-specific capture efficiencies, transcript-length correction, different probe behavior, changes in the reference panel or non-monotone transformations. The ability to preserve ordering under a mathematical transform is therefore narrower than real platform invariance.

## Stability, validation and performance assessment

Bagging averages predictors obtained from resampled training data [12], which can reduce variance in unstable learners. Stability selection [13] supplies a principled motivation for repeatedly selecting predictors, although the specific frequency ranking in this project is a heuristic and does not inherit formal false-selection guarantees. In high-dimensional survival data, a useful stable predictor need not use one unique reproducible gene list: correlated genes may be interchangeable, whereas cohort or batch shifts can still produce unstable risks.

Nested cross-validation reduces optimism from selecting and evaluating hyperparameters on the same folds [14]. Nevertheless, repeated iterative experimentation on a previously examined cohort introduces research-level adaptation not eliminated by nesting within a single run. Corrected repeated-CV intervals [15] are approximate and account for dependence only heuristically. An external patient bootstrap conditional on a fitted model estimates sampling variability of that evaluation, not the uncertainty of the entire development and selection procedure.

Discrimination alone is insufficient. Time-dependent ROC/AUC handles the evolving risk sets [16]. Censoring-weighted Brier error assesses probability prediction [17]. Calibration-in-the-large, calibration slope, individual calibration and clinical net benefit are distinct evaluation targets. TRIPOD+AI [18], PROBAST+AI [19] and practical external-validation guidance [20,21] motivate explicit reporting of model development, case mix, predictor and endpoint compatibility, uncertainty and applicability. This report uses these principles as a guide; it is not a completed formal TRIPOD or PROBAST assessment.

## Research gaps and hypotheses

The gaps motivating this work are framed as methodological questions, rather than assertions that no prior work addresses them. First, does biological structure add predictive value beyond strongly regularized individual genes in a small-event cohort? Second, can a fixed patient-local representation preserve survival information across incompatible expression scales without external-outcome fitting? Third, can the pipeline resist changes in training-patient selection and missing genes while maintaining absolute survival probability accuracy? Fourth, can complementary views and calibration-aware selection improve the same held-out patients rather than only increase model complexity? Finally, can the apparent advantages survive truly independent evaluation?

Our falsifiable hypotheses were that biological structure and adaptive graph learning would enhance molecular discrimination; stable screening would reduce high-dimensional instability; relative representations would improve portability; and bagging, fusion and shrinkage would balance discrimination, calibration and stability. Results support some of these hypotheses only partially, and reject others in the studied cohorts. No novelty priority or comprehensive systematic literature review is claimed; the literature here is a targeted narrative synthesis of relevant primary methods and reporting guidance.

# Cohorts, endpoints and data quality

## Development cohort: TCGA-COAD

The supplied processed data audit in `StabPathSurv_Nibi.zip` reports 481 expression samples (all reported primary tumor sample type 01), 458 unique patients and 13 patients with repeated aliquots. The processed matrix contains 458 rows and 40,968 genes with uniquely mapped nonmissing gene symbols; clinical records are linked by patient identifier. Duplicate aliquots are aggregated by patient median after a log2(raw + 1) transformation. The historical implementation describes the raw abundance as TPM, and its million-sum behavior is consistent with normalized abundances, but the upstream quantification pipeline and TPM identity have not been independently established. The report therefore calls this the documented log abundance scale rather than certifying TPM provenance.

Of 458 patients, 455 had valid survival information, including 102 recorded deaths. Twenty-one valid records had zero recorded time (seven deaths); these were excluded from the primary analysis rather than assigned arbitrary follow-up. The resulting 434 patients contained 95 deaths and 339 censored observations. This differs from a preliminary alive/dead count and is the denominator used for the main experiments. Sensitivity to exclusion of zero-day deaths is still required; their exclusion can change the target population. The event fraction is 21.89%, not a mortality probability at a fixed horizon.

| Cohort flow | Patients / samples | Deaths |
|:--|--:|--:|
| Original expression samples | 481 | — |
| Unique expression patients | 458 | — |
| Valid survival records | 455 | 102 |
| Excluded zero-time records | 21 | 7 |
| Primary positive-time cohort | 434 | 95 |
| Censored within primary cohort | 339 | — |

The stage-free clinical study used age, sex and grouped recorded tissue/site labels, omitting AJCC stage and unverified prior treatment. Among the 434 patients, age was missing for 33, sex unknown for 3, site unknown for 45, and 32 had labels outside expected colon categories. This includes recorded prostate, breast, liver and kidney labels. These require clinical source and patient linkage verification, not silent reinterpretation as primary colon sites. Stage-inclusive source audit reported 87 unknown stage values in the 458-person processed population. In every subsequent genomic-only model, clinical attributes are excluded from predictors; time and event remain supervision only.

Censoring limits precision at longer horizons. The three-scenario audit reports 43, 64 and 74 deaths by 1, 2 and 3 years, and 47, 166 and 254 censored before those horizons. Overall development KM survival was approximately 0.895, 0.830 and 0.778. Follow-up support must be checked before interpreting horizon-specific results. These are cohort-level descriptive estimates, not an externally validated calibration curve.

## Exploratory external cohort: AC-ICAM

AC-ICAM is the colon cancer cohort published by Roelands et al. [3], with samples from Leiden University Medical Center, diagnosed 2001–2015. The cBioPortal DataHub study `coad_silu_2022` is the project source for patient, sample and normalized gene expression files [22]. The project obtained the public expression table through Git LFS. The expression file has 18,355 gene rows and 348 matched sample columns. The evaluation includes 348 patients, 156 observed deaths and 192 censored observations, with no excluded patients in the transfer studies. The median observed time (54.54 months) is not median Kaplan–Meier survival. OS months were converted to days using 365.25/12. The equivalence of the OS time origin to TCGA remains independently unverified.

The published atlas and cBioPortal resources are evidence of a separate source cohort, but disjoint identifiers alone do not prove patient independence. The normalized expression file represents EDASeq-normalized counts, not a validated TPM replacement. The human raw transcriptomic data are controlled-access (dbGaP phs002978.v1.p1), not directly available as unrestricted FASTQ; the public microbiome sequencing accession should not be confused with the human transcriptome. No external abundance transformation was inferred from outcomes. Exact external file hashes are recorded in the supplementary ledger.

| Property | TCGA development | AC-ICAM evaluation |
|:--|:--|:--|
| Eligible patients | 434 | 348 |
| Deaths / censored | 95 / 339 | 156 / 192 |
| Observed event fraction | 21.89% | 44.83% |
| Input abundance scale | Log documented normalized abundance | EDASeq counts for ranks |
| Genes in source table | 40,968 | 18,355 |
| Shared transfer universe | 10,490 | 10,490 |
| Design role | Repeated development | Exploratory external |

# Shared survival-learning and evaluation framework

## Notation and censored likelihood

For patient $i$, let $x_i$ denote tumor expression, $T_i$ observed follow-up time, and $d_i$ an indicator of observed death. Under right censoring, $T_i=\min(T_i^*,C_i)$, where $T_i^*$ is event time and $C_i$ censoring time. The target is $S(t\mid x)=P(T^*>t\mid x)$. At horizon $t$, risk is $R_i(t)=1-S_i(t)$. Censoring-aware estimation requires assumptions about the censoring mechanism; observed event fractions do not substitute for survival probabilities.

The original neural architecture and GenoSurv-R v3 use piecewise-exponential likelihood. For nonnegative interval hazard $\lambda_{ik}$ and observed exposure $y_{ik}$, the event-interval index is $k_i$ and

$$\ell_i=d_i\log\lambda_{i,k_i}-\sum_k\lambda_{ik}y_{ik},\qquad S_i(t)=\exp\left[-\sum_k\lambda_{ik}y_k(t)\right].$$

The softplus hazard head guarantees nonnegative rates; censored cases contribute exposure but not an event log-rate. The fixed day edges are 0, 90, 180, 365.25, 730.5, 1095.75, 1461, 1826.25, 2556.75, 3652.5 and 5000 (implementation-specific tail handling). The transfer Cox models use Breslow ties. For linear score $\eta_i=\beta^\top z_i$, the negative penalized objective per observed death is

$$L(\beta)=-\frac{1}{D}\sum_{i:d_i=1}\left[\eta_i-\log\sum_{j:T_j\ge T_i}e^{\eta_j}\right]+\frac{\lambda}{2}\|\beta\|_2^2,$$

where $D=\sum_i d_i$. For repeated event times this expression implements the Breslow approximation. The fitted survival curve is $S_i(t)=\exp[-\widehat H_0(t)e^{\eta_i}]$ with training-estimated baseline and consistent centering. The v2 elastic net substitutes $\lambda(0.5\|\beta\|_1+0.25\|\beta\|_2^2)$; v2 M6 uses a nonlinear tanh Cox score, not a piecewise likelihood. The actual implementations apply numerical safeguards and frozen scaling; no test outcomes estimate the baseline.

## Validation and leakage boundaries

The major experiments use five event-stratified outer folds repeated twice (base seed 2026). Every patient contributes one held-out prediction per repeat per supported arm. Inner validation or holdouts are confined to outer training patients; exact designs evolved (original holdout, nested three-fold, and repeated holdouts in the controlled optimization). Feature filtering, survival-score screening, scaling, pathway selection and tuning are repeated within the corresponding fitting partition. Patient-local rank features and annotation-only candidate definitions can be computed without other patients' outcomes or distributions, so they can be cached without fitting cross-patient statistics. The frozen shared universe uses AC-ICAM gene availability; this is assay-adapted development, not entirely target-blind design.

The final full-TCGA fit reselects its parameters from training-only validation and is saved separately from CV. Full-cohort predictions on TCGA are not validation predictions. Historical results are retained; each additive patch uses a new output directory. External scoring uses locked parameters and development survival baseline, with no outcome-based threshold, sign inversion, model choice or recalibration. The repeated observation of AC-ICAM performance informed the v2 and v3 design, so neither is confirmatory. Model-level leakage precautions do not eliminate project-level selection bias.

## Metrics and interpretation

Harrell C estimates concordance on comparable censored pairs, with tied risk contributing 0.5. In transfer experiments the risk is the fixed three-year mortality score, and the comparison uses available observed event ordering, not a three-year binary outcome. A time-dependent cumulative/dynamic AUC distinguishes deaths by a given horizon from individuals still event-free beyond that horizon with censoring weights. The unweighted mean of the three AUCs is reported in transfer versions. Censoring and case mix can influence both metrics.

For predicted survival $S_i(t)$ and estimated censoring survival $\widehat G$, a standard inverse-probability-of-censoring-weighted (IPCW) Brier score is

$$BS(t)=\frac1n\sum_i\left[\frac{I(T_i\le t,d_i=1)S_i(t)^2}{\widehat G(T_i^-)}+\frac{I(T_i>t)(1-S_i(t))^2}{\widehat G(t)}\right].$$

Transfer v1–v3 use evaluation-cohort censoring weights and a 25-point equally spaced 1–3-year grid (trapezoidal integration normalized by interval length), marking unsupported horizons unavailable (including low censoring survival below 0.05). The original RBN evaluation used the three reported horizons, with different metric conventions; historical IBS/AUC comparisons are not directly matched. The actual prediction baseline is the Kaplan–Meier estimate from the fitting partition, not the evaluation KM. Define skill and individualization gain as

$$\mathrm{Skill}=1-\frac{IBS_{model}}{IBS_{train\ KM}},\quad \Delta_{ind}=IBS_{mean\ only}-IBS_{model}.$$

The mean-only curve is the average predicted curve in the evaluation cohort, replicated to all patients. It diagnoses whether individualized variation adds value relative to the model's own mean; it is not a deployable training-only reference. Fold skill is averaged over fold-specific ratios, not computed from ratios of headline mean IBS. Risk SD, range, percentiles and number of distinct risks quantify dispersion; a range below 0.01 is flagged as near-constant, but variation alone is not evidence of utility.

The v1 seed agreement quantifies random-initialization sensitivity. From v2 onward five separate 80% event-stratified training subsamples are refitted and all ten pairwise Spearman correlations on the same held-out patients are averaged. V3 refits complete ensembles. Hyperparameters remain fixed, so the measure is conditional stability, not stability of re-tuning. Constant risk has undefined Spearman and cannot meet a target requiring every pair valid. Internal fold SD is descriptive. Approximate corrected repeated-CV intervals use $SE=s_d\sqrt{1/m+\overline{n_{test}/n_{train}}}$; external intervals use 1,000 paired patient-bootstrap draws with censoring weights recomputed. These intervals are nominal and conditional on fitted models, with no adjustment for multiple comparisons or historical model selection.

# First-generation StabPathSurv and three-scenario experiments

## Architecture and initial experiment

StabPathSurv used training-fold expression filtering and Cox-score screening, gene standardization, selected-gene Reactome pathway activities and a graph of pathway nodes. In the first configuration the screen retained up to 512 genes and 120 pathways. The network encodes scalar pathway values, learns sigmoid gates and attention pooling, and estimates interval hazards via a compact feed-forward head. Fixed GNN uses the prescribed pathway adjacency for message passing, whereas adaptive GNN uses patient-specific attention restricted to the graph mask, with residual/normalization layers. Clinical features, when permitted, enter a separate encoder. The pathway MLP omits graph message passing, preserving the representation and pooling. This isolates the additional graph operation rather than comparing wholly different feature modalities.

The first run included stage-inclusive clinical inputs. Of 70 planned outer model-fold rows, 68 were successful. Clinical Cox and elastic-net Cox each failed on repeat 1 fold 5 due to singular matrix inversion. The strongest observed mean was clinical Cox (0.709358 over nine successful folds), not adaptive GNN (0.579799). On nine comparable folds the paired clinical-minus-adaptive difference was +0.104, smaller than the difference of unmatched headline averages. Pathway MLP was stronger than adaptive GNN by approximately 0.036 across ten matched folds. Fixed and adaptive GNN were essentially tied. Final adaptive checkpoint fitting was completed but its predictions were not independent validation.

| Stage-inclusive model | Successful folds | C mean | AUC mean | IBS |
|:--|--:|--:|--:|--:|
| Clinical Cox | 9/10 | 0.7094 | 0.7146 | 0.12263 |
| Random survival forest | 10/10 | 0.6318 | 0.6514 | 0.13486 |
| Elastic-net Cox | 9/10 | 0.6185 | 0.6399 | 0.13154 |
| Pathway MLP | 10/10 | 0.6154 | 0.6258 | 0.13627 |
| DeepSurv | 10/10 | 0.5969 | 0.6042 | 0.13552 |
| Fixed GNN | 10/10 | 0.5803 | 0.5941 | 0.13998 |
| Adaptive GNN | 10/10 | 0.5798 | 0.5943 | 0.14135 |

## Matched genomic, clinical and multimodal scenarios

To distinguish the contribution of expression from clinical features, the project developed three independently specified scenarios with identical patient/fold assignments. S1 genomic-only uses no clinical predictors; S2 clinical-only uses verified available baseline fields (stage and prior treatment excluded in this experiment); S3 multimodal combines these two. The genomic branch used 256 screened genes and up to 90 pathways. Across 15 model/scenario combinations and ten folds, all 150 evaluations succeeded. The supplied archive audit recomputed the 150 concordances from OOF survival/time/event scores and found agreement, with finite, bounded, nonincreasing forecasts. This verifies saved prediction consistency, not all upstream joins or censoring choices.

| Model | Clinical C | Genomic C | Multimodal C |
|:--|--:|--:|--:|
| Cox | 0.5664 | 0.5575 | 0.5791 |
| RSF | 0.5640 | 0.5597 | 0.5754 |
| DeepSurv | 0.5612 | 0.5617 | 0.5772 |
| Pathway MLP | — | **0.5837** | 0.5834 |
| Fixed GNN | — | 0.5492 | 0.5791 |
| Adaptive GNN | — | 0.5502 | **0.5843** |

![Matched stage-free scenarios. Missing clinical-only pathway bars are not evaluated arms.](figures/F02_scenarios.png){width=95%}

The best genomic C-index was 0.583743 with AUC 0.597347 and IBS 0.138551. The multimodal adaptive GNN achieved 0.584319, a difference of only 0.000575 versus genomic MLP, insufficient to claim meaningful incremental benefit. The genomic fixed GNN achieved the lowest IBS (0.135645), illustrating disagreement between metrics. Multimodal adaptive GNN improved over its genomic counterpart by +0.0341 (9/10 folds), but one fold contributed +0.1737; omitting it descriptively reduced the mean gain to +0.0186. Neither an isolated high fold nor an unmatched stage-inclusive comparison is confirmatory evidence. Mean pathway gates were about 0.815 genomic and 0.814 multimodal, insufficient to establish meaningful graph adaptation.

Across folds 904 distinct selected genes appeared, with 19 in all ten and 71 in at least eight; 200 pathways were selected, 26 in all ten. These overlapping training sets do not constitute independent replications. Early frequently screened genes include KRT8P12, DOC2GP, BANF1P2, ANKRD24, PPFIA4 and GABRD; their biological significance requires independent validation and annotation checks. These experiments redirected development toward genomic-only stability rather than graph complexity.

# GenoSurv-R and controlled neural optimization

## GenoSurv-R v2: stable gene and pathway Cox views

This version tested whether repeated outcome-informed feature screening and simpler Cox models would outperform the neural reference. In each fitting partition, expression prevalence/variance filtering and scaling preceded eight 80% event-stratified subsamples without replacement. Genes were ranked by frequency among the top 256 absolute Cox scores, with training full-sample score as tie break. Ridge Cox considered 32, 64 or 128 genes. A second branch averaged standardized expression across all eligible genes in Reactome pathways of size 8–250, screened pathways and pruned redundancy (absolute correlation >0.94), and tested 16, 32 or 64 activities. Penalties were 0.03, 0.3 and 3. A fixed 50:50 blend of training-standardized branch scores was separately scaled by a one-dimensional penalized Cox fit; a nested selector chose among branches/blend by a 0.01 tolerance rule. No clinical input was used.

Reported developmental C-indices were 0.571238 for stable gene Cox, 0.549853 for pathway Cox, 0.564866 for the fixed blend and 0.557437 for the nested selector. Stable genes led this family but did not exceed the original genomic Pathway MLP. The result weakened the hypothesis that simple pathway fusion adds reliable value. These headline values are carried from the project history; the original full numerical GenoSurv result CSVs were not supplied in the accessible archive for this report, so AUC/IBS and fold-level uncertainty are not reconstructed from synthetic tests.

## GenoSurv-R v3: gene, pathway and dual-view MLP

The next design used compact gene and pathway MLP encoders (initial hidden width eight; 64/128 genes or 16/32 pathways), separate train-fitted screens and two learned fusion gates initialized at 0.5. It retained the piecewise-exponential survival objective. The dual-view model was selected only if its inner NLL improved on the best single view by more than 0.002; median inner best epoch determined full outer refitting with a minimum of five epochs. The reported gene MLP, pathway MLP, dual MLP and nested selector C-indices were 0.544261, 0.527853, 0.562875 and 0.548107, respectively. Fusion helped numerically within that family but did not surpass the earlier Pathway MLP; no reliable evidence favored a more complicated neural architecture. Full raw results and exact confidence intervals remain unavailable here.

## Pathway MLP optimization: protocol control and failure to improve

The original genomic Pathway MLP used documented log abundance, training-only prevalence and Cox screening, up to 256 genes and 90 pathways, hidden width 32, dropout 0.25, AdamW learning rate 0.001 and weight decay 0.001, batch size 32, maximum 90 epochs and patience 15. Thirteen configurations varied one factor at a time: gene count (128/512), pathway count (45/135), width (16/48), dropout (0.15/0.40), weight decay (0.0001/0.01) or learning rate (0.0003/0.003), plus the baseline. The first nested optimization used three inner folds, median selected epoch and one-SE-style preference for a simpler candidate within mean NLL tolerance; the primary comparison was the optimized model versus the nested baseline, not a historical run. Its full original real-cohort summary is not available in the supplied report sources; its method and tested implementation are retained.

The revised controlled optimization v2 corrected comparability concerns using repeated 80/20 inner holdouts (matched training fractions and initialization) and distinct pure-NLL, one-SE and best-C selection rules. All 50 outer metric rows were reconstructed from the user-supplied console log (Supplement S03). The original protocol was reproducible at 0.583095; the matched baseline was much weaker (0.536463), highlighting sensitivity to splitting and early stopping. The one-SE model returned to the historical C level but increased IBS from 0.138335 to 0.146740. NLL and C selectors improved over the matched baseline numerically but not the historical C and Brier combination. Therefore optimizing after repeated cohort inspection did not establish a better model.

| Optimization v2 arm | C-index | Mean AUC | IBS |
|:--|--:|--:|--:|
| Historical replication | 0.583095 | 0.597634 | 0.138335 |
| Matched baseline | 0.536463 | 0.542021 | 0.139745 |
| Best NLL | 0.570571 | 0.581288 | 0.144800 |
| One-SE | 0.583465 | 0.598061 | 0.146740 |
| Best C | 0.570842 | 0.579119 | 0.145238 |

## Epoch and seed stability investigation

The next investigation tracked checkpoint-by-seed behavior, risk dispersion, Brier error and early selection. Its policy study compared a single seed chosen by training-only NLL, five-seed ensemble using a common NLL-selected epoch, a guarded ensemble with additional exploratory dispersion/extreme-risk heuristics, and a fixed ten-epoch five-seed ensemble. Averaging survival probabilities, rather than score ranks, preserved valid curves. Outer checkpoint diagnostics were exploratory; no outer test-based choice of individual epoch was presented as independent validation.

| Policy | C | AUC | IBS | Mean risk SD |
|:--|--:|--:|--:|--:|
| Fixed ten epochs, five seeds | 0.578394 | 0.589051 | 0.138153 | 0.07510 |
| Training guarded ensemble | 0.576242 | 0.585352 | 0.138801 | 0.04348 |
| Training NLL ensemble | 0.573458 | 0.582334 | 0.140319 | 0.02847 |
| Training NLL single | 0.563943 | 0.575726 | 0.139288 | 0.02714 |

The fixed ten-epoch ensemble was selected as the historical locked candidate despite slightly lower C than the original. The guarded rule was not formal calibration; the small risk SD in NLL ensembles showed that model selection based on likelihood alone can favor limited variation. Seed averaging did not guarantee improved discrimination. This stage culminated in a frozen five-member pathway model with 256 selected genes, up to 90 pathways, training-only scaling, hazard parameters and model manifest. It remains immutable.

# External deployment challenge and Transfer v1

## The failed abundance compatibility gate

The initial external-validation framework required the same Ensembl feature identities and documented log2(TPM+1) input as development. AC-ICAM provides normalized counts on a symbol-labeled platform. Only 161 of 256 selected genes matched by the provisional symbol approach (62.89%, below the required 95%); the reported fraction of compared standardized values with absolute z greater than five was 0.5585. Thus a direct abundance-model evaluation was blocked. A numeric score from an incompatible model would have been scientifically misleading. Earlier unrestricted raw-FASTQ acquisition assumptions were corrected when controlled access was established. The locked abundance model was preserved rather than silently refit or impute an incompatible target cohort.

## Rank representation and augmentation

Transfer v1 built a fixed universe $U$ of 10,490 genes by exact symbol intersection of TCGA, AC-ICAM gene availability and Reactome, with Ensembl internal identifiers. A historical annotation crosswalk has not yet been independently verified. Within each patient, for the $m_i$ observed genes in $U$, use

$$r_{ig}=\frac{\operatorname{midrank}_i(x_{ig})-0.5}{m_i}.$$

Average ranks handle ties, missing genes remain NaN (not measured zero), and no target-cohort mean or variance is fitted. The inherited detectability filter was computed in training abundance (documented transformed value >1 for at least 10% of patients), Cox-screened up to 256 genes and constructed up to 90 pathways. Three arms used the same pathway MLP architecture: abundance, ranks, and ranks with masking (primary). Rank and masked arms shared exact preprocessing and seeds. The five-seed, ten-epoch protocol alternated clean epochs with assay-wide 10% and 20% random masking on even epochs, recomputing ranks after masking. All arms were evaluated under seven matched clean/stress scenarios, with identical held-out masks and no outcome-driven stress tuning. Abundance versus rank is a pipeline comparison because selection may differ.

## Results and the discovery of prediction collapse

| Arm (internal CV) | C | Mean AUC | IBS | Seed rho |
|:--|--:|--:|--:|--:|
| Abundance | 0.51733 | 0.52902 | 0.14314 | 0.99206 |
| Rank | 0.51650 | 0.50995 | 0.14182 | 0.65287 |
| Rank masked | 0.52731 | 0.51474 | 0.14182 | 0.60875 |

The primary rank-masked gain over rank was 0.01081 C, with approximately 97% of the net gain concentrated in one fold (R2F4). The common monotone scale shift left ranks unchanged; abundance IBS increased from 0.14314 to 0.36123 (about +152%). Masking improved risk agreement under gene-specific shift (0.72319 to 0.79436) and structured omission (0.67582 to 0.75240), but did not provide strong clean discrimination. The main goal of scale invariance was achieved; the goal of informative prognosis was not.

| External arm | C (95% interval) | Mean AUC | IBS | Skill | Seed rho |
|:--|:--|--:|--:|--:|--:|
| Rank | 0.47706 (0.42157–0.52915) | 0.52371 | 0.152970 | 0.110% | −0.1100 |
| Rank masked | 0.47549 (0.41949–0.52785) | 0.52549 | 0.152977 | 0.105% | −0.0520 |
| Train KM | 0.50000 | 0.50000 | 0.153138 | 0% | — |

External coverage was 100%, by construction of the assay-adapted universe; no actual missing-gene case was tested. The rank-masked versus rank paired C difference was −0.001567 (95% interval −0.004900 to +0.001689), and IBS difference was +0.000007 (−0.000004 to +0.000021). No clear benefit was established. A read-only KM baseline audit reproduced the reported error. The rank model's three-year risk SD was 0.001664 (0.166 percentage points); masked 0.001775 (0.178 pp), with total risk ranges below one percentage point and negative seed agreement. These forecasts were near population-only; near-KM Brier scores did not demonstrate patient-level prognostic skill. This failure motivated a representation and learning-objective redesign rather than forcing predictions to spread.

![External C-index and between-patient risk dispersion over the transfer iterations. Dispersion is diagnostic, not itself a success criterion.](figures/F03_transfer.png){width=97%}

# Transfer v2: stable relative pathway survival learning

## Candidate representation and training

V2 retained the fixed 10,490-gene universe. The annotation-only plan uses Reactome pathways with 8–250 mapped genes, deduplicating identical memberships; 1,712 pathways, 4,096 sampled within-pathway pairs, and 3,420 pathway contrasts were generated. Each retained pathway supplies up to four sampled unordered gene pairs; contrast partners are sampled with Jaccard overlap at most 0.25, deduplicated and capped. This is a deterministic seeded design, not an experimentally curated causal interaction graph. For a pathway $P$, a pair $(g,h)$ and contrast $(P,Q)$,

$$A_i(P)=\frac{1}{|P\cap O_i|}\sum_{g\in P\cap O_i}(2r_{ig}-1),$$

$$B_i(g,h)=I(r_{ig}>r_{ih})+\tfrac12 I(r_{ig}=r_{ih}),\quad D_i(P,Q)=A_i(P)-A_i(Q).$$

Here $O_i$ is the observed gene set. Pathway activities require at least half the mapped members; pairs require both genes. Unavailable features are imputed to the training mean in standardized space. Remove near-zero variance and prune candidates with absolute training Pearson correlation >0.95 to a retained feature; clip z scores at ±8. The stable multi-view models rank features using 12 event-stratified bootstrap draws, top three times the view budget, and frequency/sign agreement with the full training Cox score. Across views prune in pathway, pair, contrast order. This heuristic does not guarantee controlled selection error.

The ten arms comprise two gene-independent baselines (training KM and piecewise intercept), abundance and rank Ridge-Cox (64 genes each), pathway Ridge and elastic-net Cox (32 each), pair Cox and contrast Cox (32 each), stable multi-view Ridge-Cox (up to 12 per view, at most 36), and a 16-hidden-unit tanh Cox MLP on the same multi-view features (60 fixed epochs). Three-fold inner CV tunes penalties by maximum mean clean C, with ridge grid 0.1, 1, 10 and elastic/MLP grid 0.01, 0.1, 1. Final M5 uses 33 features and penalty 10. The selected model is refitted on full training and not averaged across stability subsamples. Closed-form intercept baselines are important because any survival model must be compared with the no-gene alternative.

## Internal and external outcomes

The real v2 development job 29384981 completed in 2:14, peak memory about 1.21 GiB; the external job 29385130 completed in 40 seconds. All 1,050 reported iterative inner, outer and resampling Cox convergence flags were true. The ten arms produce 700 fold/scenario records. The external run evaluates nine compatible arms; abundance is excluded rather than forced across incompatible scales. The full matrices are in Supplement S07 and S09.

| V2 model | Internal C | Internal IBS | External C | External IBS | External skill |
|:--|--:|--:|--:|--:|--:|
| B0 KM | .5000 | .141904 | .5000 | .153138 | 0% |
| B1 Piecewise | .5000 | .141795 | .5000 | .153071 | +0.044% |
| B2 Abundance | .5546 | .154385 | — | — | — |
| B3 Rank gene | **.5807** | .151114 | **.6089** | **.149102** | +2.636% |
| M1 Pathway ridge | .5473 | .150910 | .5881 | .156670 | −2.306% |
| M2 Pathway elastic | .5386 | .161399 | .6057 | .153898 | −0.496% |
| M3 Pair | .5409 | .160061 | .5461 | .355894 | −132.401% |
| M4 Contrast | .5236 | .155557 | .5987 | .175094 | −14.337% |
| M5 Stable multi-view | .5120 | .169865 | .6060 | .149503 | +2.374% |
| M6 Multi-view MLP | .5076 | .173588 | .6082 | .150419 | +1.776% |

All genomic arms had negative internal Brier skill. B3 reached the internal point target 0.58, whereas primary M5 missed it. M5 internal stability was 0.585508 (target 0.85) and its individualization gain was −0.027702; risk SD increased to 0.148544, but the predictions were excessively variable relative to their information content. Every corrected internal paired M5 contrast reported in the supplied log includes zero. This demonstrates that curing near-constant predictions does not automatically produce calibrated probability estimates.

External results were stronger: B3 C 0.608874 (0.559951–0.656925) and mean AUC 0.686555; M5 C 0.605983 (0.558547–0.656912) and mean AUC 0.660756. M5 skill +2.374% had nominal 95% interval +0.630% to +4.243%, but the lower limit is below the 2% numerical target. B3 skill interval −0.347% to +5.980% includes zero. M5 minus B3 paired C = −0.002891 (−0.040944 to +0.039671), IBS +0.000401 (−0.003268 to +0.004002); neither establishes superiority. The distinction between one interval excluding zero and another including it is not a direct evidence of a difference between the models. All seven genomic arms had 100% selected-feature coverage. External three-year observed KM was 0.734986; B3 predicted 0.832972 on average, M5 0.789543. Positive individualization gain (B3 +0.007934, M5 +0.004113) shows a useful within-cohort risk ordering relative to their own mean curves. B3 external resampling rho 0.711339 and M5 0.606153 remained below target.

## Complementarity and regularization audit

External Spearman agreement between B3 and M5 was 0.68692 (Pearson 0.67903); only 15 of their top 35 predicted high-risk patients overlapped (Jaccard 0.2727). Top 20% overlap was 40 of 70 (Jaccard 0.40), and top 25% overlap 54 of 87 (Jaccard 0.45). Their mean absolute three-year risk difference was 0.05457. M5 versus M6 Spearman was 0.99801 and Pearson 0.99628, making the nonlinear comparator highly redundant in this evaluation. Pathway ridge and elastic net were also highly correlated (0.94614). Incomplete agreement is only a rationale for testing complementarity; it may reflect noise rather than unique information.

Both final B3 and M5 selected the largest available ridge penalty (10). From the three final inner folds, B3 mean IBS decreased from 0.173705 at 0.1 to 0.141484 at 10; M5 from 0.190245 to 0.141261. C also improved at the boundary. The original selector maximized C, which can retain highly overconfident probabilities. B3's outer fold C ranged 0.394975–0.720548. Under a simulated gene-specific shift, B3 retained near-identical C (0.580077 versus 0.580660) while IBS worsened 77.7% (0.268537). M5 under shift deteriorated even more (IBS 0.331583). These findings motivated expanded regularization, actual bootstrap model aggregation, and a Brier-aware objective, not another neural architecture.

# Transfer v3: CASR-Surv methodology

## Ten-arm ablation design

V3 is an additive implementation using v1's universe and v2's feature plan. B1 and B2 recreate the original B3 and M5 fitting protocols on the same folds; full-cohort locked models never score their own TCGA validation cases. The new primary M7 is fixed before evaluation. All ten arms use the same outcome, outer partitions and held-out stress scenarios.

| Arm | Method and purpose |
|:--|:--|
| B0 | Training KM; no expression |
| B1 | Original v2 B3 rank gene Ridge-Cox |
| B2 | Original v2 M5 stable multi-view Ridge-Cox |
| M1 | Calibration-aware single rank gene Cox |
| M2 | Calibration-aware single multi-view Cox |
| M3 | Bagged gene Cox, 30 members |
| M4 | Bagged multi-view Cox, 30 members |
| M5 | Fixed equal survival-curve mixture |
| M6 | Inner-selected convex survival fusion |
| M7 | Primary CASR-Surv, M6 shrunk toward KM |

For B1/B2 keep original penalty grid and C objective. The four new single/bagged branches use grid $\Lambda=\{0.1,1,3,10,30,100\}$. A candidate must yield finite C and IBS across the three inner validation folds. Define $\Theta_\epsilon=\{\theta:\overline C(\theta)\ge\max_{\theta'}\overline C(\theta')-0.01\}$. Choose the candidate minimizing mean inner IBS within this set, tie-breaking by higher C then larger penalty. This explicitly balances two metrics; the tolerance is an engineering choice, not a proven optimal noninferiority margin. It can select a heavily regularized or near-constant model when the training evidence favors it.

Each bagged branch fits 30 bootstrap samples with replacement, stratified by event class. The same bootstrap index schedule pairs branches. In each member the features, training means/SD, coefficients and baseline hazard are re-estimated; features are shared only across candidate penalties for that member. The actual bagged predictor is evaluated for every penalty inside every inner split. The convex aggregation is

$$S_i^G(t)=\frac1{30}\sum_{b=1}^{30}S_{ib}^{gene}(t),\quad S_i^P(t)=\frac1{30}\sum_{b=1}^{30}S_{ib}^{multi}(t).$$

This averages probabilities rather than coefficients across different feature sets and baseline hazards. Fusion uses $S_i^F=wS_i^G+(1-w)S_i^P$, and shrinkage uses $S_i^{CASR}=\alpha S_i^F+(1-\alpha)S_{KM}$. Both grids are 0, 0.25, 0.50, 0.75, 1. Choose fusion first then shrinkage by the same discrimination-constrained IBS rule on held-out inner predictions. This is a sequential search, not a joint 25-combination optimization. Alpha = 0 is allowed and gives a population-only curve; positive alpha preserves the ranking at a fixed horizon. Convex mixing preserves monotonic, bounded survival functions. Shrinkage is not cohort-specific calibration and cannot fix an arbitrary external baseline shift.

## Stability, robustness and integrity

Each outer training set and full development cohort produces five independent 80% subsample refits, each bagged branch still with 30 fresh bootstrap members. All ten pairwise rank correlations are evaluated on identical held-out patients. This directly assesses sensitivity to a new training set conditional on chosen weights and penalties, not within-ensemble seed agreement. Cox nonconvergence/nonfinite values abort in v3, rather than silently dropping a model. The planned 16,500 iterative fits include inner tuning, main training, conditional refits and locking. All 700 outer scenario/model rows use seven stress tests: clean; common affine $x\mapsto3x+2$; gene-specific multiplier U[0.6,1.6] and offset U[0,3]; random nested omission of 10, 20 or 35% of genes; and lowest training-mean 20% gene omission. Missingness is assay-wide for a held-out fold, not independent per patient. No stress-driven tuning or external fitting occurs.

The locked JSON bundle stores model components, weights, feature identities and order, train preprocessing and survival baselines. Independently refitted bundles and source hashes are retained. The transfer evaluators require at least 95% reference universe coverage, 50% member coverage per eligible pathway and 95% mean selected-feature availability for every member, including refits. Source hashes, exact ordering and patient-ID overlap are checked. The known external evaluator cannot silently treat another cohort as confirmatory. Its adapter is not yet implemented for a new untouched cohort.

# CASR-Surv v3 results and interpretation

## Internal discrimination, probability error and stability

Job 29387538 completed in 12 min 23 s, with peak batch memory 1,102,448 KiB (about 1.05 GiB), four CPU cores and exit 0:0. All 640 reported outer iterative Cox fits and 3,200 outer stability-refit fits converged; the 10 and 50 baseline NaN flags do not indicate failures. The full configuration was 5×2 outer, three inner, 30 members, 12 stability-selection draws and five separate refits. All ten arms locked. This is the actual scientific Nibi run, distinct from synthetic and artificial-annotation smoke tests.

| V3 arm | C-index | Mean AUC | IBS | Skill | Refit rho |
|:--|--:|--:|--:|--:|--:|
| B0 | .500000 | .500000 | .141904 | 0% | — |
| B1 | .580660 | .573320 | .151114 | −6.768% | .660658 |
| B2 | .511992 | .495306 | .169865 | −18.905% | .570202 |
| M1 | .582684 | .575068 | .148979 | −5.201% | .692960 |
| M2 | .512901 | .499433 | .152243 | −7.040% | .619242 |
| M3 | **.598932** | **.589476** | .143308 | −0.921% | .793262 |
| M4 | .572568 | .566294 | .143641 | −1.287% | .773953 |
| M5 | .584509 | .576337 | .142595 | −0.487% | .800265 |
| M6 | .589185 | .578509 | .143140 | −0.818% | .794423 |
| M7 | .569905 | .556761 | .143738 | −1.228% | .802091* |

*One M7 fold chose alpha = 0, giving constant risk and undefined rank comparisons; rho is the mean over supported folds only (90/100 valid pairs), so it is not directly comparable to all-valid M3.* B2's conditional stability differs slightly from the original v2 M5 because the refit schedule changed; main performance reproduces exactly. All genomic arms retain negative clean internal Brier skill and negative individualization gain. Among genomic arms M5 equal fusion has the lowest IBS (0.142595), but KM remains best. M3, M1, M5 and M6 meet the internal C point goal; primary M7 does not. No model meets the 0.85 stability target. M3's C improves by 0.018272 versus B1; its IBS decreases by 0.007806. Its internal stability rises by 0.132604 (20.1% relative). M4 improves versus M2 by 0.059667 C and 0.154711 stability. These comparisons reflect the bagged protocol including its separately tuned penalty, not a pure bagging-only intervention at fixed regularization. All supplied M7 corrected paired C, IBS and skill intervals include zero; direct M3-vs-B1/M1 uncertainty should be calculated from the retained matched folds rather than inferred from the means.

## Locked parameters and loss of the pathway contribution

Across ten outer folds, the mean gene fusion weight is 0.80, and five choose gene-only. Six choose no shrinkage, one chooses complete shrinkage (repeat 2 fold 4); mean alpha 0.775. Full-TCGA inner tuning chooses original penalties 10 for B1/B2, 30 for M1–M4, gene fusion $w=1$ and $\alpha=0.75$. Therefore the final primary prediction is

$$S_i^{M3}(t)=S_i^{M6}(t),\qquad S_i^{M7}(t)=0.75S_i^{M3}(t)+0.25S_{KM}(t).$$

The multi-view branch contributes zero weight to the frozen M6 and M7 predictions. We must not attribute final performance to pathway complementarity. The final M7 ordering is identical to M3 at each fixed horizon; the lower internal M7 mean C reflects the one fold that selected complete shrinkage (subject to numerical ties). That fold remains part of primary evaluation. The result is a scientific finding, not a reason to override parameters.

![Effective frozen CASR-Surv architecture. The pathway branch was learned and evaluated as a comparator but selected with zero final fusion weight.](figures/F08_architecture.png){width=95%}

## Exploratory external performance

Job 29390310 completed in 27 s (exit 0:0, four CPUs, 530,164 KiB peak batch memory, about 518 MiB). All ten models evaluated all 348 patients and 156 deaths. All reported 1,000 patient bootstrap replicates were valid. Universe and minimum pathway coverage were 100%; patient identifier overlap was zero. This was no-refit evaluation of frozen models, not untouched confirmation.

| V3 arm | C-index | Mean AUC | IBS | Skill | Refit rho |
|:--|--:|--:|--:|--:|--:|
| B0 | .500000 | .500000 | .153138 | 0% | — |
| B1 | **.608874** | **.686555** | **.149102** | +2.636% | .711339 |
| B2 | .605983 | .660756 | .149503 | +2.374% | .594709 |
| M1 | .606496 | .683337 | .150070 | +2.004% | .701446 |
| M2 | .605767 | .655949 | .151265 | +1.223% | .607993 |
| M3 | .593336 | .664044 | .150042 | +2.022% | .811570 |
| M4 | .595444 | .653672 | .150728 | +1.574% | .751857 |
| M5 | .595093 | .661523 | .150264 | +1.877% | .804815 |
| M6 | .593336 | .664044 | .150042 | +2.022% | .811570 |
| M7 | .593336 | .664044 | .150628 | +1.639% | .811570 |

![Internal versus exploratory external C-index. Dashed line denotes the historical internal target (not an external acceptance criterion).](figures/F04_v3_discrimination.png){width=96%}

B1 remains the highest point estimate for external discrimination, mean AUC and IBS. The bagged gene M3 improves conditional external stability by 0.100231 (+14.1% relative), with all ten comparisons valid, but decreases C by 0.015538. M3 retains C near 0.60 internally and externally; this is descriptive consistency, not proof of invariance to different case mix. M3's external Brier skill +2.022% meets the numerical goal, and its nominal confidence interval excludes zero but not the region below 2%. The M7 primary external skill +1.639% does not meet the numerical target. Each genomic arm's C interval excludes 0.5; eight of nine genomic arm skill intervals exclude zero, with M3/M6 equivalent predictions. These are not nine independent replications.

![Nominal percentile 95% external bootstrap intervals for C and Brier skill. All models were fit before evaluation; intervals condition on the fits.](figures/F05_external_intervals.png){width=98%}

## Paired statistical findings and component trade-offs

The direct paired M7–B0 difference in external C is +0.093336 (0.045688–0.143462); IBS difference −0.002510 (−0.004281 to −0.000838). Thus M7 is better than the development KM on these measures in this exploratory sample. Against original B1, M7's C difference is −0.015538 (−0.029787 to −0.001324), providing nominal evidence of worse discrimination. Since M3 and M7 have identical saved rankings, this C result also applies to M3. M7 minus M3 IBS is +0.000587 (0.000029–0.001176), and skill difference is −0.3832 pp (−0.8186 to −0.0178 pp). The extra shrinkage worsens overall probability error even though it modestly reduces the mean survival bias. M7 vs B2 C difference −0.012647 (−0.054794 to +0.025498) does not establish a difference. M7 vs M5 C difference −0.001756 (−0.011569 to +0.006609) likewise does not establish improvement. All these intervals are conditional, nominal and exploratory.

| Contrast (M7 minus) | C difference [95% CI] | IBS difference [95% CI] |
|:--|:--|:--|
| B0 KM | +.093336 [.045688, .143462] | −.002510 [−.004281, −.000838] |
| B1 original rank gene | −.015538 [−.029787, −.001324] | +.001527 [−.001530, .004510] |
| B2 original multi-view | −.012647 [−.054794, .025498] | +.001125 [−.000744, .003079] |
| M3 bagged gene | .000000 [.000000, .000000] | +.000587 [.000029, .001176] |
| M5 equal fusion | −.001756 [−.011569, .006609] | +.000365 [−.000074, .000798] |

The simplest useful model is not necessarily the most robust; the choice of a candidate depends on the scientific objective. B1 favors external clean discrimination, whereas M3 favors conditional stability and simulated robustness. B2 retains pathway modeling as an informative reference. M7 must be retained as v3's prespecified primary, even when it is not the best. This is a transparent negative ablation, not grounds to retroactively redefine success.

## Calibration and individualized prediction

At one, two and three years observed AC-ICAM KM is 0.881983, 0.807043 and 0.734986. All leading models overestimate survival. B1's three-year mean prediction is 0.832972 (bias +9.80 pp); M3 0.795957 (+6.10 pp), M7 0.791477 (+5.65 pp). M4's mean bias is smaller (+3.98 pp), yet its IBS is worse than M3. V2 primary B2 has three-year bias +5.46 pp, slightly better than M7, so the primary-to-primary improvement goal is not met. Population-average calibration does not establish individual calibration or calibration slope; no flexible calibration plot or clinical decision analysis is available. The Brier skill baseline remains development KM, which itself overestimates three-year survival by +4.30 pp.

![Observed evaluation KM and mean model survival predictions at three horizons. These are population-average calibration diagnostics, not calibration curves across the risk distribution.](figures/F06_calibration.png){width=94%}

The individualization gain is positive externally for B1 (+0.007934), B2 (+0.004113), M3 (+0.004116) and M7 (+0.003219). M3 risk SD is 0.033375; M7 0.025032, exactly consistent within rounding with 75% of M3. The near-constant v1 issue has not reappeared in external v3. Nevertheless, all clean internal genomic models still lose to training KM, and all have negative individualization gain. The apparently stronger external signal is plausible given different disease spectrum, treatments, follow-up, and full-cohort fitting, but requires cohort-provenance and patient-outcome alignment checks. More observed deaths do not mechanically guarantee higher C.

## Robustness and biological interpretation

All rank-based arms preserve the common monotone scale invariance. B1 loses 0.025389 C at 35% random gene omission (0.580660 to 0.555271). M3 loses only 0.003842 (0.598932 to 0.595090), a relative reduction in degradation of 84.9%. Under gene-specific shift, B1 IBS goes from 0.151114 to 0.268537 (+77.7%); M3 from 0.143308 to 0.164217 (+14.6%); M7 from 0.143738 to 0.152420 (+6.0%). Shrinking toward a constant baseline mechanically protects probability estimates against perturbation and can diminish individualization. CASR's stress superiority should not be interpreted without its lower clean C and constant-prediction fold. No stress scenario was used for tuning. Real assay missingness and gene-specific bias need separate evaluation.

![Matched TCGA stress tests. Left: random gene omission and discrimination. Right: clean versus gene-specific-shift IBS.](figures/F07_robustness.png){width=97%}

Biological feature diagnostics show that no individual gene dominates the 30-member final M3 ensemble: ENSG00000075043 appears 17/30 (positive coefficient), ENSG00000114738 15/30 (negative), ENSG00000143847 14/30 (positive), ENSG00000081479 13/30 (positive), ENSG00000150768 13/30 (negative), and ENSG00000174564 13/30 (positive). Other recurrent IDs are listed in the supplement. Coefficient signs are conditional standardized-score associations among selecting members, not causal or independent replication evidence. The multi-view model repeatedly selects pathways annotated with serotonin neurotransmitter release and clostridial neurotoxicity, and contrasts involving FGFR3 signaling. These are Reactome names associated with gene membership; they do not prove a bacterial toxin exposure or neuronal mechanism in colon cancer. Because pair/contrast candidates were sampled rather than mechanistically curated, annotation enrichment, direction and independent biological replication are required before interpretation. The final M7 has no contribution from those features.

# Challenges, solutions and residual risk

The development process exposed several distinct classes of failure. Each has a different remedy, and not every remedy resulted in higher C-index.

| Challenge | Response and evidence | Residual limitation |
|:--|:--|:--|
| Alive/dead framing | Censored survival likelihood and OS curves | Endpoint time origin unresolved |
| High dimensionality, 95 events | Fold-fitted screening, regularization, pathways | Selection remains unstable |
| Clinical leakage and ambiguous labels | Separate scenarios, omit unverified stage/treatment in stage-free design | Site joins, time origins and missingness require audit |
| Singular Cox fits | Matched later protocols; penalized solvers, convergence diagnostics | Earlier failures retained; no fabricated fold replacements |
| Neural architecture and seed sensitivity | Controlled optimization, fixed-epoch five-seed ensemble | No demonstrated improvement over historical baseline |
| Incompatible external abundance | Fail-closed coverage/scale gate; shared ranks | Upstream quantification and annotation unresolved |
| Near-constant risks | V2 relative views and Cox | Too much unreliable risk variation internally |
| Discrimination-only tuning | Expanded regularization and constrained IBS selection | Internal IBS still worse than KM |
| Training-set instability | 30-member ensembles, conditional refits | Stability target 0.85 not reached |
| Fusion and shrinkage | Nested training-only selection, ablations | Final pathway weight zero; shrinkage worse external IBS |
| Repeated cohort reuse | Freeze candidates, require new cohort | No confirmatory result yet |

Operational challenges included inconsistent Python/Torch imports (the pasted logs show duplicate `TORCH_LIBRARY` registration of Triton and import-path problems), missing or inaccessible reference GMT in the local test environment, Git LFS expression pointers requiring actual file retrieval, and SLURM/account/environment configuration. Recreating the active virtual environment/PYTHONPATH, using controlled dependencies and thread counts, and preserving additive patches restored repeatable test execution. Successful unit tests and synthetic integration checks validate code behavior under their fixtures, not scientific generalization. The real Nibi runs later verified completed full protocols.

# Overall discussion and scientific conclusions

## What the evidence supports

The main scientific contribution is an iterative, reproducible investigation of portability and stability of transcriptomic survival learning, not an empirically superior graph or deep architecture. The strongest early genomic predictor was a pathway MLP. The relative-expression representation solved a narrow but important scale invariance problem. The first relative neural model failed to preserve individual prognostic information. Penalized rank gene and biological multi-view Cox recovered external signal. Bootstrap aggregation and calibration-aware regularization reduced internal probability error and improved resampling agreement and simulated missing-gene robustness. The clean external trade-off is real: original single rank gene Cox retains the best point estimates. Additional fusion and shrinkage do not support a superiority claim.

The numerical C-index range around 0.59–0.61 is modest, and the report should not imply clinical usefulness. All evaluated primary models fail at least one prespecified goal. V3 M7 fails the internal C threshold of 0.58 (0.569905), external skill threshold of 2% (1.639%) and stability threshold of 0.85 (0.802091 internally with undefined pairs, 0.811570 externally). The external `targets.json` reports a true C flag because it evaluates the external C against the internal threshold, a reporting ambiguity that should not be interpreted as meeting internal C. M3 meets the first two numerical goals as a comparator but not the stability threshold, and the lower confidence limit of its Brier skill is below 2%. No model establishes a 2% minimum improvement with 95% confidence. Research targets were engineering goals, not clinical acceptance thresholds.

## Final evidence summary

| Model | Internal C | Exploratory external C | External skill | External stability |
|:--|--:|--:|--:|--:|
| Original genomic Pathway MLP | .583743 | Not eligible | — | — |
| Fixed epoch five-seed MLP | .578394 | Blocked | — | — |
| Transfer v1 primary | .527310 | .475490 | +0.105% | −.0520 (seed) |
| Transfer v2 primary | .511992 | .605983 | +2.374% | .606153 |
| V3 B1 (v2 B3) | .580660 | .608874 | +2.636% | .711339 |
| V3 M3 | .598932 | .593336 | +2.022% | .811570 |
| V3 M7 primary | .569905 | .593336 | +1.639% | .811570 |

C and historical AUC/IBS values across dissimilar metric conventions and feature universes are descriptive, not a controlled statistical ranking. V1 seed agreement is not the same measure as v2/v3 conditional refit agreement. Main v3 references reproduce v2 predictions, but refit schedules can differ. The exact v3 M3/M6 equality means their performance metrics are duplicated rather than independent evidence.

## Remaining methodological limitations

The small event count relative to candidate dimensions, overlapping outer training folds, adaptive reuse of TCGA, and previous AC-ICAM exploration restrict statistical inference. The current nominal intervals do not include development-stage selection uncertainty or multiple comparisons. Case mix, assay differences and censoring may alter transport; a marginal censoring model assumes sufficient independent censoring. Neither cohort's raw molecular–clinical source joins, complete endpoint origin, and every annotation mapping have been independently established in this report. Inclusion of only positive survival times may induce selection bias. The 10,490-gene universe was deliberately assay-adapted; coverage in a third cohort may be much worse. Pair/contrast names should not be overinterpreted. Rank invariance is mathematically restricted, and simulated assay missingness is not actual cross-platform validation. The selected ensemble and its conditional stability do not represent fully retuned procedural stability. Clinical incremental value, calibration slopes, net benefit, subgroup fairness, time-varying hazard assumptions and prospective utility remain unevaluated. No causal inference or treatment recommendation is supported.

The historical baseline reports and method specifications were examined together with source archives and supplied console outputs. Some early GenoSurv and first optimization result tables are unavailable at patient level; headline values are explicitly labeled historical summaries and missing values are not invented. The full v2/v3 external patient-level files reside on Nibi, not in this report workspace; the report transcribes the user's verified console summaries rather than rerunning models. The final audit on Nibi confirmed file consistency and mathematical validity, not complete provenance or endpoint equivalence. The literature foundation is a narrative review, not a systematic review of all colorectal prognostic methods.

## Freeze and confirmatory evaluation plan

Conclude major architectural optimization. Keep M7 as the primary model of the completed v3 study and preserve all results. For a *new* independent study, the proposed primary candidate is M3 (bagged rank gene), with B1 as the key simple comparator, B2 as the biological comparator, M7 as the historical primary and B0 as the training KM reference. This recommendation is post-development and must be fixed in a new protocol before any new outcomes are examined. Establish adequate events and follow-up by precision-based survival validation sample-size calculations [21] rather than a fixed arbitrary event count. Confirm disease eligibility, baseline timing, OS origin, censoring, patient independence and annotation crosswalk. Audit frozen universe coverage without choosing a model based on outcomes; do not lower eligibility thresholds after seeing performance. Predeclare metrics, paired uncertainty, calibration diagnostics and missingness handling. Evaluate frozen models without retraining or target-based recalibration; any recalibration must be labeled as separate model updating with another evaluation dataset. The adapter should be additive and its input mapping and checksums documented before scoring.

If the independent results fail to support individualized prognosis or robust transfer, report that failure rather than continue adjusting models on the same test cohort. If the simpler model matches or outperforms the ensemble, prefer parsimony for prediction while retaining the ensemble as a stability investigation. A manuscript can now be drafted around the lessons learned, but stronger biological, methodological novelty and clinical-performance claims must await further matched literature benchmarks and confirmation.

# Generative AI declaration

Reza Barzegar Nozari used ChatGPT (OpenAI) to help edit and format this report. The author is responsible for the scientific content and the interpretation of the results.

# References

1. Cancer Genome Atlas Network. Comprehensive molecular characterization of human colon and rectal cancer. *Nature*. 2012;487:330–337. [doi:10.1038/nature11252](https://doi.org/10.1038/nature11252).
2. Guinney J, et al. The consensus molecular subtypes of colorectal cancer. *Nature Medicine*. 2015;21:1350–1356. [doi:10.1038/nm.3967](https://doi.org/10.1038/nm.3967).
3. Roelands J, et al. An integrated tumor, immune and microbiome atlas of colon cancer. *Nature Medicine*. 2023. [doi:10.1038/s41591-023-02324-5](https://doi.org/10.1038/s41591-023-02324-5).
4. Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. *J Am Stat Assoc*. 1958;53:457–481. [doi:10.1080/01621459.1958.10501452](https://doi.org/10.1080/01621459.1958.10501452).
5. Cox DR. Regression models and life-tables. *J R Stat Soc B*. 1972;34:187–220. [doi:10.1111/j.2517-6161.1972.tb00899.x](https://doi.org/10.1111/j.2517-6161.1972.tb00899.x).
6. Harrell FE Jr, Lee KL, Mark DB. Multivariable prognostic models: issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. *Stat Med*. 1996;15:361–387. [PubMed](https://pubmed.ncbi.nlm.nih.gov/8668867/).
7. Ishwaran H, Kogalur UB, Blackstone EH, Lauer MS. Random survival forests. *Ann Appl Stat*. 2008;2:841–860. [doi:10.1214/08-AOAS169](https://doi.org/10.1214/08-AOAS169).
8. Katzman JL, et al. DeepSurv: personalized treatment recommender system using a Cox proportional hazards deep neural network. *BMC Med Res Methodol*. 2018;18:24. [doi:10.1186/s12874-018-0482-1](https://doi.org/10.1186/s12874-018-0482-1).
9. Reactome authors. The Reactome Pathway Knowledgebase 2024. *Nucleic Acids Res*. 2024. [PubMed 37941124](https://pubmed.ncbi.nlm.nih.gov/37941124/).
10. Geman D, d'Avignon C, Naiman DQ, Winslow RL. Classifying gene expression profiles from pairwise mRNA comparisons. *Stat Appl Genet Mol Biol*. 2004;3:Article 19. [doi:10.2202/1544-6115.1071](https://doi.org/10.2202/1544-6115.1071).
11. Foroutan M, et al. Single sample scoring of molecular phenotypes. *BMC Bioinformatics*. 2018;19:404. [doi:10.1186/s12859-018-2435-4](https://doi.org/10.1186/s12859-018-2435-4).
12. Breiman L. Bagging predictors. *Machine Learning*. 1996;24:123–140. [doi:10.1007/BF00058655](https://doi.org/10.1007/BF00058655).
13. Meinshausen N, Bühlmann P. Stability selection. *J R Stat Soc B*. 2010;72:417–473. [doi:10.1111/j.1467-9868.2010.00740.x](https://doi.org/10.1111/j.1467-9868.2010.00740.x).
14. Varma S, Simon R. Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics*. 2006;7:91. [doi:10.1186/1471-2105-7-91](https://doi.org/10.1186/1471-2105-7-91).
15. Nadeau C, Bengio Y. Inference for the generalization error. *Machine Learning*. 2003;52:239–281. [doi:10.1023/A:1024068626366](https://doi.org/10.1023/A:1024068626366).
16. Heagerty PJ, Lumley T, Pepe MS. Time-dependent ROC curves for censored survival data and a diagnostic marker. *Biometrics*. 2000;56:337–344. [doi:10.1111/j.0006-341X.2000.00337.x](https://doi.org/10.1111/j.0006-341X.2000.00337.x).
17. Graf E, Schmoor C, Sauerbrei W, Schumacher M. Assessment and comparison of prognostic classification schemes for survival data. *Stat Med*. 1999;18:2529–2545. [PubMed 10474158](https://pubmed.ncbi.nlm.nih.gov/10474158/).
18. Collins GS, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ*. 2024;385:e078378. [doi:10.1136/bmj-2023-078378](https://doi.org/10.1136/bmj-2023-078378).
19. Moons KGM, et al. PROBAST+AI: an updated quality, risk of bias, and applicability assessment tool for prediction models using regression or artificial intelligence methods. *BMJ*. 2025;388:e082505. [doi:10.1136/bmj-2024-082505](https://doi.org/10.1136/bmj-2024-082505).
20. Riley RD, et al. Evaluation of clinical prediction models (part 2): how to undertake an external validation study. *BMJ*. 2024;384:e074820. [doi:10.1136/bmj-2023-074820](https://doi.org/10.1136/bmj-2023-074820).
21. Riley RD, et al. Minimum sample size calculations for external validation of a clinical prediction model with a time-to-event outcome. *Stat Med*. 2022. [doi:10.1002/sim.9275](https://doi.org/10.1002/sim.9275).
22. cBioPortal DataHub. Colon adenocarcinoma (Sidra-LUMC, Nat Med 2023), study `coad_silu_2022`. [Study files](https://github.com/cBioPortal/datahub/tree/master/public/coad_silu_2022). Project-acquired files are identified by their SHA-256 hashes in the supplement.

# Project-source evidence

The companion supplement documents primary source archive paths, console log identifiers, method specifications, available test reports, checksums, and limitations in source availability. For the report figures and tables, historical archive means were read from the original CSVs; v2 optimization fold values and v2/v3 internal summaries/stresses were parsed from pasted logs; external results were transcribed from the user's console tables and cross-checked against the reported intervals and mathematical identities. No new empirical model fitting was performed to create the report.
