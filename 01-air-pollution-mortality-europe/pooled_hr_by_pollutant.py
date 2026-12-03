"""
Air pollution and respiratory mortality in European cohorts: preliminary random-effects pooling.

Hazard ratios from different studies refer to different exposure increments (1, 5 or 10 ug/m3),
so each log-HR is rescaled to a common increment per pollutant before DerSimonian-Laird pooling.
Rescaling assumes a log-linear exposure-response over the range considered, the standard
assumption in this literature.

Self-contained: the extracted estimates are in RAW_DATA below. Run: python pooled_hr_by_pollutant.py
"""

import math
from collections import defaultdict
import numpy as np
import matplotlib.pyplot as plt

# Define dataset: each entry represents a study-specific pollutant effect
# Columns: study, pollutant, hr_original, lci_original, uci_original, increment_original
# Original effect sizes extracted from the papers
RAW_DATA = [
    # Scotland cohort (Environmental Research 2023)
    ("Scotland2023", "PM2.5", 1.062, 1.028, 1.096, 1),
    ("Scotland2023", "PM10", 1.025, 1.005, 1.045, 1),
    ("Scotland2023", "NO2", 1.013, 1.007, 1.020, 1),
    # Switzerland cohort (Environmental Health 2023)
    ("Vienneau2023", "PM2.5", 0.981, 0.953, 1.010, 5),
    ("Vienneau2023", "NO2", 1.051, 1.031, 1.072, 10),
    ("Vienneau2023", "BC", 1.067, 1.043, 1.090, 0.5),
    ("Vienneau2023", "O3", 0.947, 0.924, 0.971, 10),
    # Netherlands/Belgium cohort (Environment International 2021)
    ("Klompmaker2021", "PM2.5", 1.058, 1.009, 1.111, 5),
    ("Klompmaker2021", "NO2", 1.038, 1.015, 1.062, 10),
    ("Klompmaker2021", "BC", 1.052, 1.028, 1.076, 0.5),
    # Multi-city time-series (IJE 2024)
    ("Yu2024", "PM2.5", 1.0068, 0.9997, 1.0139, 10),
]

# Define standard increments for each pollutant
target_increment = {
    "PM2.5": 5,
    "PM10": 10,
    "NO2": 10,
    "O3": 10,
    "BC": 1,
}


def compute_lnhr_se(hr, lci, uci):
    """Compute natural log HR and standard error from HR and confidence interval."""
    lnhr = math.log(hr)
    se = (math.log(uci) - math.log(lci)) / (2 * 1.96)  # CI is symmetric on the log scale
    return lnhr, se


# Process dataset: convert effect sizes to standard increments
converted_data = []
for study, pollutant, hr, lci, uci, inc_orig in RAW_DATA:
    lnhr_orig, se_orig = compute_lnhr_se(hr, lci, uci)
    # Determine desired increment for this pollutant
    std_inc = target_increment[pollutant]
    # Scaling factor
    factor = std_inc / inc_orig
    lnhr_std = lnhr_orig * factor
    se_std = se_orig * abs(factor)
    converted_data.append(
        {
            "study": study,
            "pollutant": pollutant,
            "increment_original": inc_orig,
            "hr_original": hr,
            "lci_original": lci,
            "uci_original": uci,
            "increment_standard": std_inc,
            "lnhr_standard": lnhr_std,
            "se_standard": se_std,
        }
    )


# Function to perform DerSimonian-Laird random-effects meta-analysis
def meta_analysis(effect_sizes, ses):
    effect_sizes = np.array(effect_sizes)
    ses = np.array(ses)
    weights_fixed = 1 / ses**2
    fixed_effect = np.sum(weights_fixed * effect_sizes) / np.sum(weights_fixed)
    # Q statistic for heterogeneity
    Q = np.sum(weights_fixed * (effect_sizes - fixed_effect) ** 2)
    df = len(effect_sizes) - 1
    # Between-study variance (tau^2)
    tau2 = (
        max(
            0, (Q - df) / (np.sum(weights_fixed) - np.sum(weights_fixed**2) / np.sum(weights_fixed))
        )
        if df > 0
        else 0
    )
    weights_random = 1 / (ses**2 + tau2)
    random_effect = np.sum(weights_random * effect_sizes) / np.sum(weights_random)
    se_random = math.sqrt(1 / np.sum(weights_random))
    return random_effect, se_random, tau2, Q, df


# Compute meta-analysis for each pollutant
meta_results = {}
by_pollutant = defaultdict(list)
for row in converted_data:
    by_pollutant[row["pollutant"]].append(row)

for pollutant, entries in by_pollutant.items():
    effect_sizes = [e["lnhr_standard"] for e in entries]
    ses = [e["se_standard"] for e in entries]
    if len(effect_sizes) > 1:  # a single study is reported as is, not pooled
        est, se, tau2, Q, df = meta_analysis(effect_sizes, ses)
        ci_low = est - 1.96 * se
        ci_high = est + 1.96 * se
        meta_results[pollutant] = {
            "lnhr_pooled": est,
            "se_pooled": se,
            "tau2": tau2,
            "Q": Q,
            "df": df,
            "ci_low": ci_low,
            "ci_high": ci_high,
            "hr_pooled": math.exp(est),
            "hr_ci_low": math.exp(ci_low),
            "hr_ci_high": math.exp(ci_high),
        }

# Example: print meta-analysis results
if __name__ == "__main__":
    print("Converted data (standard increments):")
    for row in converted_data:
        print(row)
    print("\nMeta-analysis results:")
    for pollutant, res in meta_results.items():
        print(
            f"{pollutant}: HR pooled = {res['hr_pooled']:.3f} (95% CI {res['hr_ci_low']:.3f}–{res['hr_ci_high']:.3f}), tau²={res['tau2']:.4f}, Q={res['Q']:.4f}, df={res['df']}"
        )

    # Generate forest plots
    for pollutant, entries in by_pollutant.items():
        studies = [e["study"] for e in entries]
        effect_sizes = [e["lnhr_standard"] for e in entries]
        ses = [e["se_standard"] for e in entries]
        hr = [math.exp(e) for e in effect_sizes]
        ci_low = [math.exp(es - 1.96 * se) for es, se in zip(effect_sizes, ses)]
        ci_high = [math.exp(es + 1.96 * se) for es, se in zip(effect_sizes, ses)]
        # Skip plotting if only one study
        if len(studies) < 2:
            continue
        pooled = meta_results[pollutant]
        pooled_hr = pooled["hr_pooled"]
        pooled_low = pooled["hr_ci_low"]
        pooled_high = pooled["hr_ci_high"]
        y_positions = list(range(len(studies)))
        plt.figure(figsize=(6, 3 + len(studies) * 0.4))
        # Plot individual studies
        plt.errorbar(
            hr,
            y_positions,
            xerr=[
                [hr[i] - ci_low[i] for i in range(len(hr))],
                [ci_high[i] - hr[i] for i in range(len(hr))],
            ],
            fmt="o",
            color="black",
            capsize=3,
        )
        plt.yticks(y_positions, studies)
        # Plot pooled effect
        plt.errorbar(
            pooled_hr,
            -1,
            xerr=[[pooled_hr - pooled_low], [pooled_high - pooled_hr]],
            fmt="s",
            color="blue",
            capsize=4,
            label="Pooled effect",
        )
        plt.yticks([-1] + y_positions, ["Pooled"] + studies)
        plt.axvline(1, color="red", linestyle="--")
        plt.xlabel("Hazard ratio (standardised increment)")
        plt.title(f"Forest plot for {pollutant}")
        plt.legend()
        plt.tight_layout()
        plt.show()
