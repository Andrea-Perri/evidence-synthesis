"""Reviewer 1, comment on pg 10 lines 193-195.

Sensitivity of the primary pools to the exposure-assessment methodology.
Reuses the main methodology (harmonisation, IsTotal broad-pool rule, within-study
inverse-variance aggregation, REML random effects with Knapp-Hartung-Sidik-Jonkman
intervals, REML meta-regression, 1 000-replicate permutation p-values) by importing
meta_analysis.py.

Produces the numbers reported in the revised Results and in Supplementary Table S19.

Run:  python exposure_assessment_sensitivity.py
"""

import math

import numpy as np
import pandas as pd

import meta_analysis as M

POOLS = [
    ("PM2.5", "CVD"),
    ("PM10", "CVD"),
    ("NO2", "CVD"),
    ("PM2.5", "Respiratory"),
    ("PM10", "Respiratory"),
]


def rr(res):
    return (math.exp(res["pooled"]), math.exp(res["ci_low"]), math.exp(res["ci_high"]))


def main():
    # The published permutation p-values were drawn after the full analysis had used the
    # global random stream: running it first reproduces Table S19 exactly.
    M.main()
    df = pd.read_csv(M.IN)
    df = pd.concat([df, df.apply(M.harmonise, axis=1)], axis=1)
    df["ExtrapolatedHeavily"] = df["scale"].abs() > 5
    df["ArticleKey"] = df.apply(M.ak, axis=1)
    dm = df[~df["ExtrapolatedHeavily"]].copy()

    for poll, oc in POOLS:
        grp = dm[(dm.Pollutant == poll) & (dm.OutcomeCategory == oc)]
        agg = M.aggregate(grp, broad=True)
        agg["Modelled"] = (agg["ExposureModel_class"].astype(str) != "Monitoring").astype(int)
        agg["Long"] = (agg["Term"].astype(str) == "Long").astype(int)
        y, v = agg["lnRR"].values, agg["var"].values
        print(f"\n### {poll} - {oc}  (k = {len(agg)})")
        print(
            "    overall  RR = %.3f (%.3f-%.3f), I2 = %.0f%%"
            % (*rr(M.re_hksj(y, v)), M.re_hksj(y, v)["I2"])
        )

        # exposure-assessment classes
        for cls, g in agg.groupby("ExposureModel_class"):
            if len(g) >= 3:
                r = M.re_hksj(g["lnRR"].values, g["var"].values)
                print(
                    "    %-16s k = %d  RR = %.3f (%.3f-%.3f)  I2 = %.0f%%"
                    % (cls, len(g), *rr(r), r["I2"])
                )
            else:
                print("    %-16s k = %d  (not pooled)" % (cls, len(g)))

        # model-based vs fixed-site monitoring
        for lab, mask in [("model-based", agg.Modelled == 1), ("monitoring", agg.Modelled == 0)]:
            g = agg[mask]
            if len(g) >= 3:
                r = M.re_hksj(g["lnRR"].values, g["var"].values)
                print(
                    "    >> %-13s k = %d  RR = %.3f (%.3f-%.3f)  I2 = %.0f%%"
                    % (lab, len(g), *rr(r), r["I2"])
                )

        # meta-regression: exposure-assessment indicator, unadjusted and adjusted
        x = agg["Modelled"].values.astype(float)
        if np.std(x) > 0 and len(agg) >= 6:
            t2n = M.reml_tau2(y, v)
            mr = M.metareg(y, v, np.column_stack([np.ones(len(agg)), x]))
            r2 = max(0.0, 1 - mr["tau2"] / t2n) * 100 if t2n > 0 else 0.0
            print(
                "    metareg (unadjusted): RR ratio = %.3f, p = %.4f, p_perm = %.4f, R2 = %.1f%%"
                % (math.exp(mr["beta"][1]), mr["p_hksj"][1], M.permutation_p(y, v, x, 1000), r2)
            )
            if len(agg) >= 10:  # enough df for two moderators
                X = np.column_stack([np.ones(len(agg)), x, agg["Long"].values.astype(float)])
                mr2 = M.metareg(y, v, X)
                r2b = max(0.0, 1 - mr2["tau2"] / t2n) * 100 if t2n > 0 else 0.0
                print(
                    "    metareg (+ exposure window): b_exposure = %.4f (p = %.4f); "
                    "b_long = %.4f (p = %.4f); R2 = %.1f%%"
                    % (mr2["beta"][1], mr2["p_hksj"][1], mr2["beta"][2], mr2["p_hksj"][2], r2b)
                )

        # within-window check (both methods represented only in short-term studies)
        for term in ["Long", "Short"]:
            g = agg[agg.Term.astype(str) == term]
            if len(g) >= 3:
                r = M.re_hksj(g["lnRR"].values, g["var"].values)
                line = "    %-5s-term  k = %d  RR = %.3f (%.3f-%.3f)" % (term, len(g), *rr(r))
                gm = g[g.Modelled == 0]
                if len(gm) >= 3:
                    rm = M.re_hksj(gm["lnRR"].values, gm["var"].values)
                    line += "  | monitoring only k = %d  RR = %.3f (%.3f-%.3f)" % (len(gm), *rr(rm))
                print(line)


if __name__ == "__main__":
    main()
