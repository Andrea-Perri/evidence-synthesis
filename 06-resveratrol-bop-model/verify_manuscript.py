"""Check the values reported in the article against the outputs of run_all.py.

Usage:  python verify_manuscript.py      (after python run_all.py)
Each line compares a computed value, rounded as in the article, with the value printed in the article.
Exit status 0 if every check passes.
"""

import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
R = json.load(open(os.path.join(OUT, "results.json"), encoding="utf-8"))
RB = json.load(open(os.path.join(OUT, "robustness.json"), encoding="utf-8"))
X = json.load(open(os.path.join(OUT, "extra.json"), encoding="utf-8"))


def ker(p, c):
    return next(k for k in R["ker"] if k["parent"] == p and k["child"] == c)


def q(stim, time, dose, node):
    return next(
        e
        for e in R["queries"]
        if (e["stim"], e["time"], e["dose"], e["node"]) == (stim, time, dose, node)
    )


def ev(mediator, state, node):
    return next(
        e for e in R["evidence_queries"] if e["mediator"] == mediator and e["state"] == state
    )[node]


ahr = [e for e in R["queries"] if e["stim"] == "allergic" and e["node"] == "AHR"]
wsd = RB["within_study_dose"]
ma = RB["metric_agreement"]
rev = RB["metric_refits"]["reversal_only"]

# (section, description, computed value, decimals, value printed in the article)
CHECKS = [
    ("Abstract/3.1", "primary studies", R["n_studies"], 0, 60),
    ("Abstract/3.1", "contrasts extracted", R["n_rows"], 0, 1204),
    ("Abstract/3.1", "contrasts encoded", R["net_rows"], 0, 1012),
    ("Abstract/3.1", "experimental arms", R["n_arms"], 0, 178),
    (
        "Abstract/3.1",
        "% encoded contrasts favouring RES",
        100 * R["direction_net"]["beneficial"] / R["net_rows"],
        1,
        88.9,
    ),
    ("3.1", "% no change", 100 * R["direction_net"]["no_change"] / R["net_rows"], 1, 9.6),
    ("3.1", "% adverse", 100 * R["direction_net"]["adverse"] / R["net_rows"], 1, 1.5),
    ("3.1", "studies with in vivo experiments", R["by_level_studies"]["in_vivo"], 0, 49),
    ("3.1", "studies with in vitro experiments", R["by_level_studies"]["in_vitro"], 0, 24),
    ("3.1", "allergic studies", R["by_stim_studies"]["allergic"], 0, 41),
    ("3.1", "viral studies", R["by_stim_studies"]["viral"], 0, 18),
    ("3.1", "% contrasts from mice", 100 * R["by_species_rows"]["mouse"] / R["n_rows"], 1, 62.5),
    ("3.1", "studies with juvenile animals", R["age_juvenile_studies"], 0, 11),
    ("3.1", "co-treatment contrasts", R["by_timing_rows"]["co-treatment"], 0, 520),
    ("3.1", "therapeutic contrasts", R["by_timing_rows"]["therapeutic"], 0, 398),
    ("3.1", "prophylactic contrasts", R["by_timing_rows"]["prophylactic"], 0, 72),
    (
        "3.1",
        "% values read from figures",
        100 * R["data_source"]["figure_estimate"] / R["n_rows"],
        1,
        86.5,
    ),
    ("3.1", "studies reporting randomisation", R["q_randomization"], 0, 24),
    ("3.1", "studies reporting blinding", R["q_blinding"], 0, 17),
    ("3.1", "studies with sample-size calculation", R["q_sample_size_calc"], 0, 2),
    ("3.1", "in vivo studies with >=1 high-risk SYRCLE domain", X["syr_anyhigh"], 0, 19),
    ("3.1", "contrasts as reversal fraction", R["metric"]["reversal"], 0, 699),
    ("3.1", "contrasts as relative change", R["metric"]["relative"], 0, 273),
    ("3.1", "direction/significance-only contrasts", R["metric"]["qualitative"], 0, 40),
    ("3.1", "significant beneficial changes", R["sig_beneficial"], 0, 687),
    ("3.1", "|Hedges g| > 5", R["g_abs_gt5"], 0, 127),
    ("3.1", "contrasts with computable g", R["n_g_rows"], 0, 595),
    ("3.1", "I2 lower bound (%)", X["I2"][0], 0, 67),
    ("3.1", "I2 upper bound (%)", X["I2"][1], 0, 92),
    ("3.1", "Spearman reversal vs relative change", ma["spearman"], 2, 0.85),
    ("3.1", "weighted kappa of fuzzy state", ma["weighted_kappa"], 2, 0.77),
    ("3.1", "% same state", 100 * ma["state_exact"], 0, 62),
    ("3.1", "% adjacent state", 100 * (ma["state_within1"] - ma["state_exact"]), 0, 36),
    ("3.1", "median reversal fraction", ma["median_reversal"], 2, 0.58),
    ("3.1", "median relative change", ma["median_relative"], 2, 0.44),
    ("3.1", "% relative change in lower state", 100 * ma["relative_lower_state"], 0, 37),
    ("3.2", "KERs supported by >=5 arms", sum(k["n_arms"] >= 5 for k in R["ker"]), 0, 17),
    (
        "Abstract/3.2",
        "NF-kB -> cytokines, parent reversed",
        ker("NFKB", "CYTO")["p_child_hi_given_parent_hi"],
        2,
        0.92,
    ),
    (
        "Abstract/3.2",
        "NF-kB -> cytokines, parent not reversed",
        ker("NFKB", "CYTO")["p_child_hi_given_parent_lo"],
        2,
        0.22,
    ),
    (
        "3.2",
        "mast cells -> airway cells (hi)",
        ker("MAST", "CELLS")["p_child_hi_given_parent_hi"],
        2,
        0.83,
    ),
    (
        "3.2",
        "mast cells -> airway cells (lo)",
        ker("MAST", "CELLS")["p_child_hi_given_parent_lo"],
        2,
        0.05,
    ),
    ("3.2", "cytokines -> Th2 (hi)", ker("CYTO", "TH2")["p_child_hi_given_parent_hi"], 2, 0.86),
    ("3.2", "cytokines -> Th2 (lo)", ker("CYTO", "TH2")["p_child_hi_given_parent_lo"], 2, 0.19),
    ("3.2", "remodelling -> AHR (hi)", ker("REMOD", "AHR")["p_child_hi_given_parent_hi"], 2, 0.97),
    ("3.2", "remodelling -> AHR (lo)", ker("REMOD", "AHR")["p_child_hi_given_parent_lo"], 2, 0.24),
    ("3.2", "Th2 -> mucus (hi)", ker("TH2", "MUCUS")["p_child_hi_given_parent_hi"], 2, 0.88),
    ("3.2", "Th2 -> mucus (lo)", ker("TH2", "MUCUS")["p_child_hi_given_parent_lo"], 2, 0.28),
    (
        "3.2",
        "viral replication -> cytokines (hi)",
        ker("VIRUS", "CYTO")["p_child_hi_given_parent_hi"],
        2,
        0.66,
    ),
    (
        "3.2",
        "viral replication -> cytokines (lo)",
        ker("VIRUS", "CYTO")["p_child_hi_given_parent_lo"],
        2,
        0.61,
    ),
    ("3.2", "Th2 -> IgE (hi)", ker("TH2", "IGE")["p_child_hi_given_parent_hi"], 2, 0.85),
    ("3.2", "Th2 -> IgE arms", ker("TH2", "IGE")["n_arms"], 0, 16),
    ("3.2", "AHR -> symptoms arms", ker("AHR", "SYMPT")["n_arms"], 0, 3),
    ("Abstract/3.3", "allergic AHR expected reversal, min", min(e["E"] for e in ahr), 2, 0.49),
    ("Abstract/3.3", "allergic AHR expected reversal, max", max(e["E"] for e in ahr), 2, 0.51),
    ("3.3", "allergic AHR P(>=moderate), min", min(e["Pmod"] for e in ahr), 2, 0.63),
    ("3.3", "allergic AHR P(>=moderate), max", max(e["Pmod"] for e in ahr), 2, 0.67),
    ("3.3", "AHR preventive mid", q("allergic", "preventive", "mid", "AHR")["E"], 2, 0.51),
    (
        "3.3",
        "AHR preventive mid, CrI low",
        q("allergic", "preventive", "mid", "AHR")["E_lo"],
        2,
        0.44,
    ),
    (
        "3.3",
        "AHR preventive mid, CrI high",
        q("allergic", "preventive", "mid", "AHR")["E_hi"],
        2,
        0.58,
    ),
    (
        "3.3",
        "airway cells preventive mid",
        q("allergic", "preventive", "mid", "CELLS")["E"],
        2,
        0.46,
    ),
    (
        "3.3",
        "viral replication preventive low",
        q("viral", "preventive", "low", "VIRUS")["E"],
        2,
        0.45,
    ),
    (
        "3.3",
        "viral replication preventive high",
        q("viral", "preventive", "high", "VIRUS")["E"],
        2,
        0.62,
    ),
    ("3.3", "mucus | Th2 none", ev("TH2", "none", "MUCUS"), 2, 0.27),
    ("3.3", "mucus | Th2 large", ev("TH2", "large", "MUCUS"), 2, 0.59),
    ("3.3", "Th2 | NF-kB none", ev("NFKB", "none", "TH2"), 2, 0.38),
    ("3.3", "Th2 | NF-kB large", ev("NFKB", "large", "TH2"), 2, 0.51),
    ("3.3", "Th2 | SIRT1 none", ev("SIRT1", "none", "TH2"), 2, 0.43),
    ("3.3", "Th2 | SIRT1 large", ev("SIRT1", "large", "TH2"), 2, 0.46),
    ("3.3", "median systemic animal dose (mg/kg)", R["dose_animal_median"], 0, 30),
    ("3.3", "systemic in vivo arms with dose", R["dose_systemic_arms"], 0, 42),
    ("3.3", "adult HED median (mg/kg)", R["hed_adult_median"], 1, 2.4),
    ("3.3", "20-kg child mg/day median", R["child20kg_mgday_median"], 0, 72),
    ("3.3", "20-kg child mg/day Q1", R["child20kg_mgday_iqr"][0], 0, 24),
    ("3.3", "20-kg child mg/day Q3", R["child20kg_mgday_iqr"][1], 0, 120),
    ("Abstract/3.3", "in vitro study-concentration combinations", R["invitro_arms"], 0, 78),
    ("3.3", "median in vitro concentration (uM)", R["invitro_median_uM"], 0, 20),
    ("Abstract/3.3", "in vitro concentrations <= 2.4 uM", R["invitro_le_2.4"], 0, 10),
    ("3.3", "in vitro concentrations <= 10 uM", R["invitro_le_10"], 0, 33),
    (
        "Abstract/3.3",
        "within-study dose: mean of study means",
        wsd["all"]["mean_of_study_means"],
        2,
        0.28,
    ),
    ("Abstract/3.3", "within-study dose: CI low", wsd["all"]["ci"][0], 2, 0.15),
    ("Abstract/3.3", "within-study dose: CI high", wsd["all"]["ci"][1], 2, 0.39),
    ("Abstract/3.3", "within-study dose: studies", wsd["all"]["n_studies"], 0, 20),
    ("Abstract/3.3", "within-study dose: studies positive", wsd["all"]["studies_positive"], 0, 18),
    ("3.3", "within-study dose: comparisons", wsd["all"]["n_comparisons"], 0, 154),
    ("3.3", "within-study dose in vitro: mean", wsd["in_vitro"]["mean_of_study_means"], 2, 0.26),
    ("3.3", "within-study dose in vivo: mean", wsd["in_vivo"]["mean_of_study_means"], 2, 0.17),
    ("3.4", "LOSO predictions", R["loso"]["n"], 0, 356),
    ("3.4", "LOSO studies", R["loso"]["n_studies"], 0, 56),
    ("3.4", "Brier network (context)", R["loso"]["BS_bn"], 3, 0.377),
    ("Abstract/3.4", "Brier context-only", R["loso"]["BS_direct"], 3, 0.384),
    ("Abstract/3.4", "Brier node marginal", R["loso"]["BS_marg"], 3, 0.376),
    ("3.4", "Brier uniform", R["loso"]["BS_unif"], 3, 0.388),
    ("3.4", "Brier network + upstream KEs", R["loso"]["BS_bn_ev"], 3, 0.346),
    ("3.4", "difference vs marginal", R["loso"]["BS_bn_ev"] - R["loso"]["BS_marg"], 3, -0.031),
    ("3.4", "difference CI low", R["loso"]["diff_ev_marg_ci"][0], 3, -0.049),
    ("3.4", "difference CI high", R["loso"]["diff_ev_marg_ci"][1], 3, -0.010),
    ("3.4", "predictions with a parent observed", R["loso_with_parent"]["n"], 0, 182),
    ("Abstract/3.4", "Brier with parent observed", R["loso_with_parent"]["BS_bn_ev"], 3, 0.301),
    ("Abstract/3.4", "marginal with parent observed", R["loso_with_parent"]["BS_marg"], 3, 0.361),
    ("3.4", "skill with parent observed", R["loso_with_parent"]["BSS_ev_vs_marg"], 2, 0.16),
    ("3.4", "IgE Brier network + KEs", R["loso_by_node"]["IGE"]["BS_bn_ev"], 3, 0.345),
    ("3.4", "IgE Brier marginal", R["loso_by_node"]["IGE"]["BS_marg"], 3, 0.422),
    ("3.4", "calibration: mean predicted", X["calib_pred"], 2, 0.61),
    ("3.4", "calibration: mean observed", X["calib_obs"], 2, 0.66),
    ("3.4", "reversal-only LOSO with parent, network", rev["loso"]["with_parent"]["ev"], 3, 0.289),
    (
        "3.4",
        "reversal-only LOSO with parent, marginal",
        rev["loso"]["with_parent"]["marg"],
        3,
        0.372,
    ),
    (
        "3.4",
        "clinical: RES+CMG outcomes favouring",
        RB["clinical_split"]["RES_CMG"]["favour"],
        0,
        40,
    ),
    ("3.4", "clinical: RES+CMG significant", RB["clinical_split"]["RES_CMG"]["favour_sig"], 0, 29),
    ("3.5", "SYRCLE high-risk excluded: arms remaining", X["sens_highrob"]["n_arms"], 0, 155),
    (
        "3.5",
        "SYRCLE high-risk excluded: AHR preventive",
        X["sens_highrob"]["allergic|preventive|mid|AHR"],
        2,
        0.48,
    ),
    (
        "3.5",
        "SYRCLE high-risk excluded: AHR therapeutic",
        X["sens_highrob"]["allergic|therapeutic|mid|AHR"],
        2,
        0.45,
    ),
    (
        "3.5",
        "relative-only: AHR",
        RB["metric_refits"]["relative_only"]["headline"]["allergic|preventive|mid|AHR"],
        2,
        0.39,
    ),
    (
        "3.5",
        "reversal-only: viral replication",
        rev["headline"]["viral|preventive|mid|VIRUS"],
        2,
        0.46,
    ),
]


def main():
    fails = 0
    for sec, desc, val, d, exp in CHECKS:
        got = round(val, d) if d else round(val)
        ok = abs(got - exp) < 10 ** (-d) / 2 + 1e-12
        fails += not ok
        print(
            f"{'PASS' if ok else 'FAIL'}  [{sec:13s}] {desc:52s} computed {got!s:>8}  article {exp!s:>8}"
        )
    print(f"\n{len(CHECKS) - fails} of {len(CHECKS)} checks passed")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
