# Bronchodilator test thresholds in asthmatic children: ATS/ERS 2005 vs ERS/ATS 2022

Code for Perri A, Pandolfo A, Malizia V, Shatarat O, Lazzara V, Viegi G, La Grutta S.
*Comparison of bronchodilator test thresholds: ATS/ERS 2005 vs. ERS/ATS 2022*.
Pediatric Respiratory Journal, 2025.

The 2022 ERS/ATS statement changed the definition of a positive bronchodilator test: a rise in
FEV1 of ≥ 12% of baseline became a rise of > 10% of the predicted value (the script uses only the
percentage criteria). In 482 asthmatic children aged 4–17 it counts how often the two definitions
disagree and looks at which children they disagree on.

`bronchodilator_response.R`:

1. Completes asthma severity from the inhaled corticosteroid dose when the diagnosis is missing
   (age-specific dose bands).
2. Selects asthmatic children with pre-, post-bronchodilator and predicted FEV1.
3. Classifies each child under both definitions and measures agreement (Cohen's κ).
4. Compares FEV1 z-scores across the four concordance categories.
5. Fits logistic models of a positive test on age and sex, one per definition.
6. Compares the share of positive tests between children with and without baseline obstruction
   (FEV1 < 80% predicted).

Both criteria, with FVC and the 200 mL condition added, are now in an R package with tests:
[bdresponse](https://github.com/Andrea-Perri/bdresponse).

Input: `data/tutto_o_quasi.csv`, the outpatient cohort export, which is not distributed.
Requires R (≥ 4.2):

```r
install.packages(c("dplyr", "ggplot2", "reshape2", "psych"))
```

Run from this folder: `Rscript bronchodilator_response.R`
