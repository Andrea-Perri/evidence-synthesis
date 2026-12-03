# Air pollution and cardiovascular and respiratory morbidity in Europe

Systematic review and meta-analysis (PNC ATLANTE project) on long- and short-term exposure to
PM2.5, PM10, NO2, NOx, O3, SO2 and black carbon and on cardiovascular and respiratory morbidity
(hospital admissions, emergency visits, incidence) in Europe. It includes 26 studies and
149 extracted estimates, and is in press in the *Journal of Exposure Science and Environmental
Epidemiology* (2026).

## Methods

- Harmonisation. Each RR is rescaled to a common increment (10 µg/m³; 1 µg/m³ for black
  carbon), assuming a log-linear exposure-response. Estimates that would need more than 5×
  rescaling are left out.
- Broad pools take one estimate per study: the overall estimate when the study reports one
  (`IsTotal = 1`), otherwise its sub-outcomes combined by inverse variance. Pools by sub-outcome
  (stroke, MI, COPD, asthma, …) use every row.
- Random effects: REML τ² with Hartung-Knapp-Sidik-Jonkman intervals and prediction intervals.
  A three-level model (estimates nested in source cohorts such as ESCAPE/ELAPSE) separates
  between- and within-cohort heterogeneity.
- Meta-regression on 11 moderators: univariable models with p-values from 1,000 permutations,
  and multivariable models ranked by AIC when k ≥ 10.
- Publication bias and robustness: Egger, trim-and-fill, PET/PEESE, limit meta-analysis,
  Doi plot/LFK index, Galbraith, Baujat, E-values, and BIC-based Bayesian model averaging over
  effect × heterogeneity models.
- Expected drop in CVD morbidity if mean PM2.5 came down to the WHO 2021, WHO 2005 or EU limit.
- Sensitivity analyses: without studies at high risk of bias (ROBINS-E), by exposure window, and
  by exposure assessment (models vs fixed-site monitors, asked for by a reviewer).

Every estimator is written in numpy; no meta-analysis package is needed.

## Files

| File | Purpose |
|---|---|
| `build_dataset_v7.py` | Adds the four Italian BEEP/BIGEPI studies of the search update to the v6 extraction sheet |
| `meta_analysis.py` | Full synthesis: pools, three-level models, meta-regression, bias diagnostics, figures |
| `sensitivity_robins_e.py` | Primary pools without studies at high risk of bias (ROBINS-E) |
| `stratified_pools.py` | Long-term vs short-term pools; check of dose-response feasibility |
| `exposure_assessment_sensitivity.py` | Exposure-assessment sensitivity (Supplementary Table S19); imports `meta_analysis.py` |

## Inputs (`data/`)

- `effects_curated_v7.csv`: one row per estimate (`Author, Year, Pollutant, OutcomeCategory,
  Outcome_subtype, Value, CI_low, CI_high, Increment, Term, ExposureModel_class, SourceCohort,
  IsTotal`, study-level moderators). This file is the analysis input. `build_dataset_v7.py`
  documents how it was derived from v6; the distributed v7 also carries one later correction
  (the PM10 mean of one study set to missing).
- `robinse_v7.csv`: ROBINS-E judgements per study (`Study, D1_Confounding … D7_Reporting, Overall`).

## Run

```bash
python meta_analysis.py                    # -> output/*.csv, output/figures/
python sensitivity_robins_e.py
python stratified_pools.py
python exposure_assessment_sensitivity.py
```

Requirements: `pip install -r requirements.txt`.

## Citation

*Ambient air pollution, cardiovascular and respiratory morbidity in European populations:
a systematic review and meta-analysis*. Journal of Exposure Science and Environmental
Epidemiology, in press (2026).
