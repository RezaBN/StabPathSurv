# Robust transcriptomic survival prediction across cohorts

Reza Barzegar Nozari · 3 December 2026

| Document | Read | Edit | Source |
| --- | --- | --- | --- |
| Main report | [PDF](RBN_Comprehensive_Report.pdf) | [Word](RBN_Comprehensive_Report.docx) | [LaTeX](RBN_Comprehensive_Report.tex) · [Markdown](report.md) |
| Supplement | [PDF](supplement/RBN_Supplement.pdf) | [Word](supplement/RBN_Supplement.docx) | [LaTeX](supplement/RBN_Supplement.tex) · [Markdown](supplement/supplement.md) |

The report follows the development of StabPathSurv, GenoSurv-R and CASR-Surv. Section 13 describes the use of generative AI in preparing the report. The supplement includes a data dictionary, methods, test records and a checklist for independent evaluation.

## Rebuild the documents

Run these commands from the `report/` directory. The LaTeX sources use XeLaTeX, standard Pandoc LaTeX packages, Liberation Serif and Liberation Sans. The main report embeds the PNGs in the adjacent [figures directory](figures/).

```sh
latexmk -xelatex RBN_Comprehensive_Report.tex
(cd supplement && latexmk -xelatex RBN_Supplement.tex)
```

To regenerate all eight figures in PNG and vector PDF format, run the following from this directory. The script uses aggregate CSVs and fixed values from the study. Regenerating the figures replaces the existing images.

```sh
python -m pip install -r requirements.txt
python rebuild_figures.py
```

## Read the evidence

- [Tables S01–S18](supplement/) cover baselines, scenario comparisons, optimization, model selection, transfer results, perturbation tests, calibration and feature selection. Section S2 of the supplement defines the units. Blank or NaN entries indicate unavailable values.
- [Method specifications and test records](supplement/methods/) describe the original experiments at each development stage. Some statements predate the completed analyses.
- [Report checksums](PACKAGE_SHA256.csv) cover the distributed report files, excluding the checksum list itself. [Source artifact checksums](supplement/source_artifact_sha256.csv) refer to historical inputs, including files outside this release.
- The [external output verifier](supplement/verify_v3_external.py) uses the [reported hash ledger](supplement/v3_external_reported_hashes.json) and the original external result directory. The [paired analysis script](supplement/paired_cv_audit.py) requires the original v3 fold metrics. These inputs are separate from the published aggregate tables.

The report draws on archived results and console summaries. Some historical GenoSurv and early optimization results were available only as summaries. The external evaluation remains exploratory, and the report contains no claim of independent clinical validation.
