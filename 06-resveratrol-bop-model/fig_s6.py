"""Figure S6: (A) reversal fraction vs relative change on the same rows; (B) within-study dose contrasts.
Usage: python fig_s6.py ROBUSTNESS_DIR OUT.png"""

import sys, json, collections
import numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os as _os, sys as _sys

_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import analysis as A

ROB, OUTP = sys.argv[1:3]
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
    }
)
rows = A.build_rows([o for o in A.ALL if o["analysis_set"] == "primary"])
xr, xl = [], []
for r in rows:
    if r["node"] is None or r["orient"] is None:
        continue
    c, t, u = A.num(r["mean_ctrl"]), A.num(r["mean_res"]), A.num(r["mean_unstim"])
    if None in (c, t, u) or abs(c) < 1e-12 or abs(c - u) < 1e-9 * max(1, abs(c)):
        continue
    s = r["orient"]
    if not ((s == 1 and c > u) or (s == -1 and c < u)):
        continue
    xr.append(np.clip((c - t) / (c - u), -1, 1.5))
    xl.append(np.clip(s * (c - t) / abs(c), -1, 1.5))
rb = json.load(open(f"{ROB}/robustness.json"))
ma = rb["metric_agreement"]
dr = json.load(open(f"{ROB}/within_study_dose.json"))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3))
ax[0].scatter(xr, xl, s=6, alpha=0.35, color="#3b5b92", lw=0)
ax[0].plot([-1, 1.5], [-1, 1.5], color="grey", lw=0.8, ls="--")
for p in (0.25, 0.5, 0.8):
    ax[0].axvline(p, color="#cccccc", lw=0.5)
    ax[0].axhline(p, color="#cccccc", lw=0.5)
ax[0].set_xlabel("Reversal fraction")
ax[0].set_ylabel("Oriented relative change")
ax[0].set_title(
    f"A  Same rows (n = {ma['n_rows']}); Spearman {ma['spearman']:.2f},\nweighted κ {ma['weighted_kappa']:.2f}",
    fontsize=8.5,
    loc="left",
)
by = collections.defaultdict(list)
for d in dr:
    by[(d["study"], d["level"] in ("in_vitro", "ex_vivo"))].append(d["diff"])
keys = sorted(by, key=lambda k: (k[1], np.mean(by[k])))
for i, k in enumerate(keys):
    v = by[k]
    col = "#c06030" if k[1] else "#3b5b92"
    ax[1].scatter(v, [i] * len(v), s=6, alpha=0.4, color=col, lw=0)
    ax[1].plot(np.mean(v), i, "D", ms=4, color=col)
ax[1].axvline(0, color="grey", lw=0.8, ls="--")
ax[1].set_yticks(range(len(keys)))
ax[1].set_yticklabels([k[0] for k in keys], fontsize=6.5)
ax[1].set_xlabel("Benefit x, highest minus lowest dose")
s = rb["within_study_dose"]
ax[1].set_title(
    "B  Within-study dose contrasts\n(orange in vitro, blue in vivo; ◆ study mean)",
    fontsize=8.5,
    loc="left",
)
fig.tight_layout()
fig.savefig(OUTP)
