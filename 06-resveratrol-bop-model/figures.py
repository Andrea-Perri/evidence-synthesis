"""Figures 1-3 and S2-S5 of the article, from ./out (run analysis.py first; run_all.py does it)."""

import json, math
import numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import os as _os, sys as _sys

_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import analysis as A

OUT = "out"
FIG = "fig"
import os

os.makedirs(FIG, exist_ok=True)
R = json.load(open(f"{OUT}/results.json"))
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
    }
)
SHORT = {
    "SIRT1": "SIRT1/AMPK",
    "OXID": "Redox\n(ROS↓/Nrf2↑)",
    "NFKB": "NF-κB/MAPK",
    "VIRUS": "Viral\nreplication",
    "TREG": "Treg/IL-10",
    "TH2": "Th2 cytokines",
    "CYTO": "Pro-inflamm.\ncytokines",
    "MAST": "Mast-cell/eos.\ndegranulation",
    "IGE": "IgE",
    "CELLS": "Airway\ninflamm. cells",
    "HISTO": "Histological\ninflammation",
    "MUCUS": "Mucus/\ngoblet cells",
    "REMOD": "Remodelling",
    "AHR": "AHR",
    "SYMPT": "Symptoms",
}
NODES = {n["node"]: n for n in R["nodes"]}


# ---------------- Figure 1: study flow
def fig_flow():
    fig, ax = plt.subplots(figsize=(7.6, 8.2))
    ax.axis("off")
    ax.set_xlim(0, 10)
    ax.set_ylim(-0.8, 15.6)

    def box(x, y, w, h, t, fc="white"):
        ax.add_patch(
            FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02", fc=fc, ec="black", lw=0.8)
        )
        ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=7.6)

    def arr(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="->", lw=0.8))

    ax.text(0.1, 15.35, "Main search (strings v4.1, 6 October 2026)", fontsize=8.4, weight="bold")
    box(
        0.1,
        14.0,
        5.4,
        1.1,
        "Records identified\nPubMed n = 75; Web of Science n = 83; Scopus n = 95\nTotal n = 253",
    )
    box(0.3, 12.5, 5.0, 0.9, "Unique records after de-duplication\nn = 116")
    box(6.1, 12.5, 3.6, 0.9, "Duplicates removed\nn = 137")
    box(0.3, 11.0, 5.0, 0.9, "Retained after title/abstract pre-screening\nn = 86")
    box(6.1, 11.0, 3.6, 0.9, "Clearly off-topic records\nexcluded, n = 30")
    box(0.3, 9.5, 5.0, 0.9, "Full texts assessed\nn = 81")
    box(6.1, 9.5, 3.6, 0.9, "Full text not retrieved\n(Chinese-language), n = 5")
    box(0.3, 7.9, 5.0, 0.9, "Studies meeting eligibility criteria\nn = 65", fc="#f7f4ea")
    box(
        6.1,
        7.5,
        3.8,
        1.6,
        "Excluded, n = 16\nnon-allergic/non-viral stimulus (8)\nnon-respiratory host cell (3)\nno pure-RES arm or no original data (4)\nformulation only (1)",
    )
    arr(2.8, 14.0, 2.8, 13.4)
    arr(5.3, 12.95, 6.1, 12.95)
    arr(2.8, 12.5, 2.8, 11.9)
    arr(5.3, 11.45, 6.1, 11.45)
    arr(2.8, 11.0, 2.8, 10.4)
    arr(5.3, 9.95, 6.1, 9.95)
    arr(2.8, 9.5, 2.8, 8.8)
    arr(5.3, 8.3, 6.1, 8.3)
    ax.text(
        0.1,
        7.05,
        "Check of the restrictive search filters (strings v4.2, 23 October 2026)",
        fontsize=8.4,
        weight="bold",
    )
    box(
        0.1,
        5.5,
        5.4,
        1.1,
        "Records identified without the title-restriction block\nPubMed n = 99; Web of Science n = 149; Scopus n = 202\n265 unique, of which 149 not retrieved by v4.1",
    )
    box(6.1, 5.6, 3.6, 0.9, "Excluded on title/abstract\nn = 144 (reasons in\nSupplementary Data)")
    box(
        0.3,
        3.9,
        5.0,
        1.1,
        "New full texts assessed\nn = 3 retrieved and eligible; 1 excluded\n(non-respiratory cell line); 2 not retrieved",
        fc="#f7f4ea",
    )
    arr(2.8, 5.5, 2.8, 5.0)
    arr(5.5, 6.05, 6.1, 6.05)
    box(0.3, 2.4, 5.0, 0.9, "Studies included in the model\nn = 68", fc="#e8eef7")
    arr(2.8, 3.9, 2.8, 3.3)
    ax.annotate(
        "",
        xy=(0.55, 3.3),
        xytext=(0.55, 7.9),
        arrowprops=dict(arrowstyle="->", lw=0.8, color="0.45", linestyle=(0, (4, 3))),
    )
    box(
        0.1,
        0.8,
        3.1,
        1.3,
        f"Pre-clinical studies\n(primary analysis set)\nn = {R['n_studies']}; {R['n_rows']:,} outcome rows\n{R['n_arms']} experimental arms",
        fc="#e8eef7",
    )
    box(
        3.5,
        0.8,
        2.8,
        1.3,
        "External validation\n(sensitivity set)\nclinical n = 6*\nin vivo, impure RES n = 1",
        fc="#f3f3f3",
    )
    box(
        6.7,
        0.8,
        3.2,
        1.3,
        f"Encoded in the network\n{R['net_rows']:,} rows\n({R['n_rows'] - R['net_rows']} rows outside\nthe network domains)",
        fc="#f3f3f3",
    )
    arr(2.0, 2.4, 1.65, 2.14)
    arr(3.6, 2.4, 4.9, 2.14)
    arr(3.2, 1.45, 6.68, 1.45)
    ax.text(
        0.1,
        0.1,
        "*R078 shares the trial registration of R079 and was excluded as a duplicate population.",
        fontsize=7,
    )
    fig.savefig(f"{FIG}/Fig1_flow.png", bbox_inches="tight")
    plt.close(fig)


# ---------------- Figure 2: BOP network
POS = {
    "SIRT1": (0.8, 6.4),
    "TREG": (0.8, 3.6),
    "VIRUS": (0.8, 0.6),
    "OXID": (3.0, 7.8),
    "NFKB": (3.0, 5.0),
    "TH2": (5.2, 5.8),
    "CYTO": (5.2, 2.4),
    "IGE": (7.4, 7.8),
    "MAST": (9.8, 7.8),
    "CELLS": (7.4, 3.8),
    "MUCUS": (9.8, 5.8),
    "REMOD": (9.8, 3.6),
    "HISTO": (9.8, 1.0),
    "AHR": (12.0, 4.8),
    "SYMPT": (14.0, 2.4),
}


def fig_dag():
    fig, ax = plt.subplots(figsize=(8.2, 5.0))
    ax.axis("off")
    ax.set_xlim(-0.2, 15.0)
    ax.set_ylim(-0.4, 8.9)
    ker = {(k["parent"], k["child"]): k for k in R["ker"]}
    cmap = plt.get_cmap("RdBu_r")
    for (p, c), k in ker.items():
        x1, y1 = POS[p]
        x2, y2 = POS[c]
        hi, lo = k["p_child_hi_given_parent_hi"], k["p_child_hi_given_parent_lo"]
        lift = (hi - lo) if (hi is not None and lo is not None) else 0
        col = cmap(0.5 + lift / 2)
        lw = 0.6 + 2.8 * min(k["ess"], 17) / 17
        ax.add_patch(
            FancyArrowPatch(
                (x1, y1),
                (x2, y2),
                arrowstyle="-|>",
                mutation_scale=8,
                lw=lw,
                color=col,
                shrinkA=22,
                shrinkB=26,
                connectionstyle=(
                    "arc3,rad=-0.25" if (p, c) == ("VIRUS", "SYMPT") else "arc3,rad=0.06"
                ),
                alpha=0.9,
            )
        )
    layercol = {
        "MIE": "#fde0c5",
        "KE-molecular": "#fbe9a8",
        "KE-cellular": "#d4ecc1",
        "KE-tissue": "#c7e0ef",
        "KE-organ": "#c7e0ef",
        "BO-organ": "#e3cfe9",
        "BO-organism": "#e3cfe9",
    }
    for nd, (x, y) in POS.items():
        n = NODES[nd]
        ax.add_patch(
            FancyBboxPatch(
                (x - 0.85, y - 0.55),
                1.7,
                1.1,
                boxstyle="round,pad=0.03",
                fc=layercol[A.LAYER[nd]],
                ec="black",
                lw=0.6,
                zorder=4,
            )
        )
        ax.text(
            x,
            y + 0.12,
            SHORT[nd],
            ha="center",
            va="center",
            fontsize=6.0,
            fontweight="bold",
            zorder=5,
        )
        ax.text(
            x,
            y - 0.36,
            f"k={n['studies']} · r={n['rows']}",
            ha="center",
            va="center",
            fontsize=5.6,
            zorder=5,
        )
    ax.text(
        0.0,
        8.75,
        "Context nodes (stimulus, timing, dose band) → every node (leak term)",
        fontsize=6.8,
        style="italic",
    )
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-1, 1))
    sm.set_array([])
    cb = fig.colorbar(sm, ax=ax, fraction=0.025, pad=0.01)
    cb.set_label(
        "KER concordance lift\nP(child≥mod | parent≥mod) − P(child≥mod | parent≤small)",
        fontsize=6.5,
    )
    cb.ax.tick_params(labelsize=6)
    fig.savefig(f"{FIG}/Fig2_network.png", bbox_inches="tight")
    plt.close(fig)


# ---------------- Figure 3: evidence gap map
def fig_gap():
    order = A.ORDER
    cols = [
        ("allergic", "in_vitro"),
        ("allergic", "in_vivo"),
        ("allergic", "preventive"),
        ("allergic", "therapeutic"),
        ("viral", "in_vitro"),
        ("viral", "in_vivo"),
        ("viral", "preventive"),
        ("viral", "therapeutic"),
    ]
    M = np.array([[R["gap"][f"{nd}|{s}|{c}"] for s, c in cols] for nd in order])
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    im = ax.imshow(M, cmap="YlGnBu", aspect="auto", vmin=0, vmax=max(20, M.max()))
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            ax.text(
                j,
                i,
                str(M[i, j]) if M[i, j] else "–",
                ha="center",
                va="center",
                fontsize=7.5,
                color="white" if M[i, j] > 12 else "black",
            )
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([f"{c.replace('_', ' ')}" for s, c in cols], rotation=40, ha="right")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([SHORT[n].replace("\n", " ") for n in order])
    ax.axvline(3.5, color="black", lw=1)
    ax.text(1.5, -1.3, "Allergic", ha="center", fontweight="bold")
    ax.text(5.5, -1.3, "Viral", ha="center", fontweight="bold")
    ax.spines[:].set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04)
    cb.set_label("Number of studies")
    fig.savefig(f"{FIG}/Fig3_gapmap.png", bbox_inches="tight")
    plt.close(fig)


# ---------------- Figure 4: forest of pooled g by node
def fig_forest():
    rows = []
    for nd in A.ORDER:
        for st in ("allergic", "viral"):
            m = [
                x for x in R["meta"] if x["node"] == nd and x["stim"] == st and x["level"] == "all"
            ]
            if m:
                rows.append(m[0])
    fig, ax = plt.subplots(figsize=(6.6, 7.0))
    y = np.arange(len(rows))[::-1]
    for yi, m in zip(y, rows):
        c = "#2b5d9b" if m["stim"] == "allergic" else "#c0392b"
        ax.plot([m["lo"], m["hi"]], [yi, yi], color=c, lw=1.2)
        ax.plot(m["g"], yi, "s", color=c, ms=3 + 1.2 * math.sqrt(m["k"]))
        ax.text(
            14.6,
            yi,
            f"{m['g']:.2f} [{m['lo']:.2f}; {m['hi']:.2f}]  k={m['k']}  I²={m['I2']:.0f}%",
            va="center",
            fontsize=6.5,
        )
    ax.set_yticks(y)
    ax.set_yticklabels(
        [
            f"{SHORT[m['node']].replace(chr(10), ' ')} ({'A' if m['stim'] == 'allergic' else 'V'})"
            for m in rows
        ],
        fontsize=7,
    )
    ax.axvline(0, color="grey", lw=0.7, ls="--")
    ax.set_xlim(-3, 14.4)
    ax.set_xlabel("Benefit-oriented Hedges' g (random effects, study-level composites)")
    ax.plot([], [], "s", color="#2b5d9b", label="Allergic")
    ax.plot([], [], "s", color="#c0392b", label="Viral")
    ax.legend(loc="lower right", frameon=False)
    fig.savefig(f"{FIG}/Fig4_forest.png", bbox_inches="tight")
    plt.close(fig)


# ---------------- Figure 5: posterior queries
def fig_queries():
    Q = R["queries"]
    nodes = ["TH2", "CELLS", "MUCUS", "REMOD", "AHR", "SYMPT"]
    fig, axes = plt.subplots(
        1, 2, figsize=(7.4, 3.6), sharey=True, gridspec_kw={"width_ratios": [3, 2]}
    )
    ax = axes[0]
    off = {"low": -0.25, "mid": 0, "high": 0.25}
    mk = {"preventive": "o", "therapeutic": "^"}
    col = {"low": "#9ecae1", "mid": "#4292c6", "high": "#08519c"}
    for i, nd in enumerate(nodes):
        for t in ("preventive", "therapeutic"):
            for d in ("low", "mid", "high"):
                q = [
                    x
                    for x in Q
                    if x["stim"] == "allergic"
                    and x["time"] == t
                    and x["dose"] == d
                    and x["node"] == nd
                ][0]
                xx = i + off[d] + (0.08 if t == "therapeutic" else -0.08)
                ax.errorbar(
                    xx,
                    q["E"],
                    yerr=[[q["E"] - q["E_lo"]], [q["E_hi"] - q["E"]]],
                    fmt=mk[t],
                    color=col[d],
                    ms=4,
                    lw=0.8,
                    capsize=0,
                )
    ax.set_xticks(range(len(nodes)))
    ax.set_xticklabels(
        [SHORT[n].replace("\n", " ") for n in nodes], rotation=30, ha="right", fontsize=7
    )
    ax.set_ylabel("Expected reversal of the stimulus effect\n(posterior mean, 95% CrI)")
    ax.set_title("Allergic context", fontsize=9)
    ax.set_ylim(0, 0.9)
    for d in ("low", "mid", "high"):
        ax.plot([], [], "s", color=col[d], label=f"{d} dose")
    for t in ("preventive", "therapeutic"):
        ax.plot([], [], mk[t], color="grey", label=t)
    ax.legend(fontsize=6.5, frameon=False, ncol=2, loc="upper left")
    ax = axes[1]
    nodes2 = ["VIRUS", "CYTO", "CELLS", "AHR"]
    for i, nd in enumerate(nodes2):
        for t in ("preventive", "therapeutic"):
            for d in ("low", "mid", "high"):
                q = [
                    x
                    for x in Q
                    if x["stim"] == "viral"
                    and x["time"] == t
                    and x["dose"] == d
                    and x["node"] == nd
                ][0]
                xx = i + off[d] + (0.08 if t == "therapeutic" else -0.08)
                ax.errorbar(
                    xx,
                    q["E"],
                    yerr=[[q["E"] - q["E_lo"]], [q["E_hi"] - q["E"]]],
                    fmt=mk[t],
                    color=col[d],
                    ms=4,
                    lw=0.8,
                )
    ax.set_xticks(range(len(nodes2)))
    ax.set_xticklabels(
        [SHORT[n].replace("\n", " ") for n in nodes2], rotation=30, ha="right", fontsize=7
    )
    ax.set_title("Viral context", fontsize=9)
    fig.tight_layout()
    fig.savefig(f"{FIG}/Fig5_queries.png", bbox_inches="tight")
    plt.close(fig)


# ---------------- Figure 6: dose translation
def fig_dose():
    D = json.load(open(f"{OUT}/dose_arms.json"))
    V = json.load(open(f"{OUT}/invitro_conc.json"))
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
    ax = axes[0]
    sysd = [d for d in D if d[3] == "systemic"]
    sp_c = {"mouse": "#2b5d9b", "rat": "#e67e22", "pig": "#27ae60"}
    for i, d in enumerate(sorted(sysd, key=lambda z: z[6])):
        ax.plot(d[6] * 20, i, "o", color=sp_c.get(d[1], "grey"), ms=3.5)
    ax.set_xscale("log")
    ax.set_xlabel("Paediatric equivalent dose, mg/day\n(20-kg child, FDA body-surface scaling)")
    ax.set_ylabel("Systemic in vivo arms (ranked)")
    ax.set_yticks([])
    for s, c in sp_c.items():
        ax.plot([], [], "o", color=c, label=s)
    ax.legend(frameon=False, fontsize=6.5, loc="lower right")
    ax.set_title("A  In vivo doses", fontsize=9, loc="left")
    ax = axes[1]
    v = np.array(sorted(x[1] for x in V))
    ax.hist(np.log10(v), bins=np.arange(-3.25, 3, 0.25), color="#7f8c8d", edgecolor="white")
    ax.axvline(math.log10(2.4), color="#c0392b", ls="--")
    ax.text(
        math.log10(2.4) - 0.08,
        ax.get_ylim()[1] * 0.92,
        "C$_{max}$ after 5 g\n(≈2.4 µM)",
        color="#c0392b",
        fontsize=6.5,
        ha="right",
        va="top",
    )
    ax.set_xlabel("In vitro / ex vivo concentration, log$_{10}$ µM")
    ax.set_ylabel("Experimental arms")
    ax.set_title("B  In vitro concentrations", fontsize=9, loc="left")
    fig.tight_layout()
    fig.savefig(f"{FIG}/Fig6_dose.png", bbox_inches="tight")
    plt.close(fig)


# ---------------- Figure 7: LOSO validation
def fig_loso():
    L = json.load(open(f"{OUT}/loso_records.json"))
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
    ax = axes[0]
    lab = [
        ("BS_unif", "Uni-\nform"),
        ("BS_marg", "Node\nmarginal"),
        ("BS_direct", "Context\nonly"),
        ("BS_bn", "Network\n(context)"),
        ("BS_bn_ev", "Network\n+ upstr.\nKEs"),
    ]
    sub = [x for x in L if x["has_parent"]]
    for j, (k, l) in enumerate(lab):
        m_all = np.mean([x[k] for x in L])
        m_sub = np.mean([x[k] for x in sub])
        ax.bar(j - 0.18, m_all, 0.36, color="#95a5a6")
        ax.bar(j + 0.18, m_sub, 0.36, color="#2b5d9b")
    ax.set_xticks(range(len(lab)))
    ax.set_xticklabels([l for k, l in lab], fontsize=6.5)
    ax.set_ylabel("Multiclass Brier score (lower = better)")
    ax.set_ylim(0.25, 0.4)
    ax.bar(0, 0, color="#95a5a6", label=f"all held-out predictions (n={len(L)})")
    ax.bar(0, 0, color="#2b5d9b", label=f"with ≥1 upstream KE observed (n={len(sub)})")
    ax.legend(frameon=False, fontsize=6.3, loc="upper right")
    ax.set_title("A  Leave-one-study-out", fontsize=9, loc="left")
    ax = axes[1]
    p = np.array([x["p_ev"] for x in L])
    y = np.array([x["obs_hi"] for x in L])
    qs = np.quantile(p, np.linspace(0, 1, 6))
    for i in range(5):
        m = (p >= qs[i]) & (p <= qs[i + 1])
        ax.plot(p[m].mean(), y[m].mean(), "o", color="#2b5d9b", ms=3 + m.sum() / 15)
    ax.plot([0, 1], [0, 1], "k--", lw=0.6)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Predicted P(reversal ≥ moderate)")
    ax.set_ylabel("Observed membership ≥ moderate")
    ax.set_title("B  Calibration (network + upstream KEs)", fontsize=9, loc="left")
    fig.tight_layout()
    fig.savefig(f"{FIG}/Fig7_validation.png", bbox_inches="tight")
    plt.close(fig)


# ---------------- Supplementary: fuzzy membership, sensitivity
def fig_fuzzy():
    xs = np.linspace(-0.2, 1.1, 400)
    M = np.array([A.fuzzify(x) for x in xs])
    fig, ax = plt.subplots(figsize=(5, 2.4))
    for i, s in enumerate(A.STATES):
        ax.plot(xs, M[:, i], label=s)
    ax.set_xlabel("Benefit scale x (fraction of stimulus-induced change reversed)")
    ax.set_ylabel("Membership")
    ax.legend(frameon=False, fontsize=7, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.2))
    fig.savefig(f"{FIG}/FigS1_fuzzy.png", bbox_inches="tight")
    plt.close(fig)


def fig_sens():
    S = R["sensitivity"]
    keys = [k for k in S[0] if "|" in k]
    fig, ax = plt.subplots(figsize=(7, 4))
    y = np.arange(len(S))[::-1]
    mk = ["o", "s", "^", "D", "v"]
    for j, k in enumerate(keys):
        ax.plot([s[k] for s in S], y, mk[j], label=k.replace("|", " / "), ms=4)
    ax.set_yticks(y)
    ax.set_yticklabels([s["name"] for s in S], fontsize=7)
    ax.set_xlabel("Expected reversal (posterior mean)")
    ax.legend(fontsize=6, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2)
    fig.savefig(f"{FIG}/FigS2_sensitivity.png", bbox_inches="tight")
    plt.close(fig)


for f in (fig_dag, fig_gap, fig_forest, fig_queries, fig_dose, fig_loso, fig_fuzzy, fig_sens):
    f()
print("ok")
