# Air pollution and respiratory mortality in Europe

Script from the systematic review and meta-analysis of air pollution and cause-specific mortality
in Europe (PNC ATLANTE project), published in *Scientific Reports* (2026),
doi:[10.1038/s41598-026-57501-6](https://doi.org/10.1038/s41598-026-57501-6).

`pooled_hr_by_pollutant.py` is the preliminary pooling for respiratory mortality. The studies
report hazard ratios per 0.5, 1, 5 or 10 µg/m³; the script rescales them to one increment per
pollutant (assuming a log-linear relation), pools them with DerSimonian-Laird random effects and
draws a forest plot for each pollutant.

The extracted estimates are typed into the script, so it runs without input files:

```bash
python pooled_hr_by_pollutant.py
```

Requirements: `pip install -r requirements.txt`.

## Citation

Stanisci et al. *Air pollution and cause-specific mortality in EU: a review integrating
meta-analysis and meta-regression*. Scientific Reports, 2026. doi:10.1038/s41598-026-57501-6
