# Analysis code from published studies

Andrea Perri, PhD candidate in Biodiversity (University of Palermo), Institute of Translational
Pharmacology, National Research Council of Italy (CNR-IFT), Palermo.

This repository holds the analysis code of papers on respiratory and environmental health where I
handled the data and the statistics. There is one folder per paper. The code is the version used
for the article, tidied up and commented; for 01 it is the preliminary pooling script. Folder 06
belongs to an article that is still under review.

| # | Paper | What the code does | Stack |
|---|---|---|---|
| 01 | [Air pollution and cause-specific mortality in Europe](01-air-pollution-mortality-europe/), *Scientific Reports* 2026 | Random-effects pooling by pollutant, after rescaling the hazard ratios to a common exposure increment | Python |
| 02 | [Air pollution and cardiovascular/respiratory morbidity in Europe](02-air-pollution-morbidity-europe/), *J Expo Sci Environ Epidemiol*, in press | The whole meta-analysis in numpy: REML + HKSJ, three-level model, meta-regression ranked by AIC with permutation tests, trim-and-fill, PET/PEESE, E-values, BIC model averaging, limit meta-analysis, sensitivity to risk of bias and to exposure assessment | Python |
| 03 | [Bronchodilator test thresholds, ATS/ERS 2005 vs ERS/ATS 2022](03-bronchodilator-response-criteria/), *Pediatric Respiratory Journal* 2025 | Reclassifies 482 asthmatic children under both criteria; Cohen's κ, logistic models, response by baseline obstruction | R |
| 04 | [Galectin-10 in nasal inflammation](04-galectin-10-nasal-inflammation/), *Biomolecules* 2026 | One-class support vector clustering, missForest imputation, Fisher's discriminant ratio | R |
| 05 | [Italian Place Standard Tool for Children](05-place-standard-tool-children-validation/), *Frontiers in Public Health* 2026 | Psychometric validation (polychoric EFA, CFA, measurement invariance, IRT, bootstrap reliability, MICE), plus NLP checks on the translation and on the children's free-text answers (multilingual embeddings, BERTopic) | Python |
| 06 | [Resveratrol in allergic and viral airway inflammation](06-resveratrol-bop-model/), under review | Fuzzy-Bayesian beneficial outcome pathway built on 1,388 preclinical contrasts, validated leaving one study out at a time; a separate script checks 113 numbers reported in the article | Python |

## Conventions

- Each project reads its inputs from its own `data/` folder, which is not in the repository.
  Clinical and questionnaire data can't be shared, and the extraction sheets are published with
  the articles. Study 01 needs no input files; study 06 uses the article's Zenodo deposit.
- Run each script from its own folder. Outputs are written there and are not tracked.
- Random seeds are fixed, so the same inputs give the same numbers.

## Requirements

- Python 3.10 or later. Each Python project has its own `requirements.txt`.
- R 4.2 or later. The R projects give the `install.packages()` line in their README.

The Python code is formatted with black and checked with ruff (pyflakes rules).

## Licence and citation

The code is under the MIT licence (`LICENSE`); no data are included. If you reuse one of the
pipelines, please cite the article it comes from (the reference is in the project README) and,
if you like, this repository (`CITATION.cff`).
