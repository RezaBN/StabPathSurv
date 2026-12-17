# StabPathSurv

**Robust transcriptomic survival prediction across cohorts**  
Reza Barzegar Nozari · Research report · 3 December 2026

[Read the report](report/RBN_Comprehensive_Report.pdf) · [Supplement](report/supplement/RBN_Supplement.pdf) · [Results tables](report/supplement/) · [Code and setup](docs/setup.md)

Can a model trained on gene expression in one colon cancer cohort predict overall survival in another? This project compares pathway neural networks, regularized Cox models and ensembles. It examines how the models rank patients, estimate survival probabilities and respond to changes in the training sample or the genes measured.

The development cohort comprised 434 patients with colon adenocarcinoma from TCGA-COAD, including 95 observed deaths. Exploratory evaluation used 348 patients from AC-ICAM, including 156 observed deaths. The transfer models ranked expression within each sample across a shared set of 10,490 genes.

> **Research status**  
> Earlier AC-ICAM results informed later model designs. Confirmation in an independent cohort remains pending. These models are for research only.

## What changed when the model moved between cohorts?

The original rank-based Cox model (B1) recorded the highest external C-index. Averaging 30 bootstrap models (M3) gave more consistent rankings across training samples, with a lower external C-index. The prespecified CASR-Surv model (M7) mixed the M3 survival curves with the training Kaplan–Meier curve. This preserved the external ranking and slightly increased prediction error. M7 missed its prespecified performance targets.

| Selected v3 model | TCGA mean C-index | AC-ICAM C-index (95% interval) | AC-ICAM Brier skill | AC-ICAM refit correlation |
| --- | ---: | ---: | ---: | ---: |
| B0 · Training Kaplan–Meier | 0.5000 | 0.5000 (0.5000–0.5000) | 0.00% | — |
| B1 · Rank gene ridge Cox | 0.5807 | 0.6089 (0.5600–0.6569) | +2.64% | 0.7113 |
| B2 · Multi-view ridge Cox | 0.5120 | 0.6060 (0.5585–0.6569) | +2.37% | 0.5947 |
| M3 · Bagged rank gene Cox | 0.5989 | 0.5933 (0.5457–0.6435) | +2.02% | 0.8116 |
| M7 · CASR-Surv, primary | 0.5699 | 0.5933 (0.5457–0.6435) | +1.64% | 0.8116 |

Harrell’s C-index measures how often the model correctly orders comparable patients by risk. Brier skill measures the reduction in integrated prediction error over years 1–3 relative to B0. Refit correlation is the mean Spearman correlation of risks across pairs of training subsamples. The intervals use 1,000 patient bootstrap samples and condition on the fitted models.

See the full [internal results](report/supplement/S08_transfer_v3_internal.csv), [external results](report/supplement/S10_transfer_v3_external.csv) and [paired comparisons](report/supplement/S15_v3_external_paired.csv).

## How sensitive were predictions to missing genes?

![Two internal stress tests compare ranking as genes are omitted and prediction error after a gene-specific shift.](report/figures/F07_robustness.png)

With 35% of genes randomly omitted, the mean C-index fell by 0.0038 for M3 and 0.0254 for B1. These were [simulations on held-out TCGA patients](report/supplement/S12_transfer_v3_stress.csv). AC-ICAM covered the full shared gene set.

## Explore the project

- [Report sources and figures](report/) include the editable Word, LaTeX and Markdown files, eight figures, and the plotting script.
- [Supplementary materials](report/supplement/) include 18 tables, method specifications, historical test reports and analysis scripts.
- [Transfer v1](docs/transfer-v1.md) introduced within-sample ranks and masking. [Transfer v2](docs/transfer-v2.md) compared gene, pathway and multi-view representations. [Transfer v3](docs/transfer-v3.md) tested calibration-aware selection, bagging, fusion and shrinkage.
- [Python modules](src/stabpath_surv/), [command-line scripts](scripts/), [tests](tests/) and [Slurm jobs](slurm/) contain the three transfer extensions.

### Rebuild the figures

Run these commands from the repository root in a Python environment. They regenerate the eight PNG and PDF pairs in `report/figures/` using aggregate values. They do not fit models or require patient data.

```sh
python -m pip install -r report/requirements.txt
python report/rebuild_figures.py
```

### Run the transfer experiments

The transfer modules extend the original RBN project. They require four base modules that are absent from this release. Training also requires the original processed data and pathway annotations. See the [setup guide](docs/setup.md) for the dependency list, expected paths and test commands. Patient-level data, individual predictions and fitted model files are excluded.

## Citation

Barzegar Nozari, Reza. *Robust transcriptomic survival prediction across cohorts*. Research and technical report, 3 December 2026. See [CITATION.cff](CITATION.cff) for citation metadata.
