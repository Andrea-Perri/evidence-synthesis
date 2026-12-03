"""SYRCLE-based sensitivity analyses, additional exclusions (nanoparticle formulations,
no-stimulus controls), Egger tests and Figure S7 (funnel plot).
Run through run_all.py, from this folder: reads ./out, writes ./out/extra.json and ./fig."""

import os, sys, json, math, glob, collections

sys.argv = ["x"]  # analysis.py reads sys.argv on import; neutralise it
import numpy as np
import os as _os, sys as _sys

_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import analysis as A
from scipy import stats
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("fig", exist_ok=True)
R = json.load(open("out/results.json"))
RB = json.load(open("out/robustness.json"))
prim = [o for o in A.ALL if o["analysis_set"] == "primary"]
rows = A.build_rows(prim)
arms = A.build_arms(rows)
KEYS = [
    "allergic|preventive|mid|CELLS",
    "allergic|preventive|mid|AHR",
    "allergic|therapeutic|mid|AHR",
    "viral|preventive|mid|VIRUS",
    "viral|preventive|mid|CYTO",
]


def headline(m):
    out = {}
    for k in KEYS:
        st, t, d, nd = k.split("|")
        out[k] = A.summ(A.propagate(m, (st, t, d))[nd])[0]
    return out


X = {}
base = headline(A.fit(arms))
X["base"] = base
# SYRCLE
S = {}
for f in sorted(
    glob.glob(
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "syrcle", "batch*.json")
    )
):
    for s in json.load(open(f)):
        S[s["study_id"]] = s
invivo = {r["study_id"] for r in rows if r["level"] == "in_vivo"}
S = {k: v for k, v in S.items() if k in invivo}
D = [f"D{i}" for i in range(1, 11)]
nlow = {k: sum(v[d]["j"] == "Low" for d in D) for k, v in S.items()}
nhigh = {k: sum(v[d]["j"] == "High" for d in D) for k, v in S.items()}
X["syr_n"] = len(S)
X["syr_counts"] = {d: dict(collections.Counter(v[d]["j"] for v in S.values())) for d in D}
X["syr_anyhigh"] = sum(1 for v in nhigh.values() if v > 0)
json.dump(S, open("out/syrcle.json", "w"))
arms_s = [
    (
        dict(
            a,
            w=a["w"] / a["q"] * (0.5 + 0.5 * nlow[a["study"]] / 10),
            q=0.5 + 0.5 * nlow[a["study"]] / 10,
        )
        if (a["level"] == "in_vivo" and a["study"] in S)
        else a
    )
    for a in arms
]
X["sens_syr"] = dict(n_arms=len(arms_s), **headline(A.fit(arms_s)))
ah = [a for a in arms if not (a["level"] == "in_vivo" and nhigh.get(a["study"], 0) > 0)]
X["sens_highrob"] = dict(n_arms=len(ah), **headline(A.fit(ah)))
rf = [r for r in rows if not (r["study_id"] == "R008" and "formulation=Res NPs" in r["notes"])]
X["np_rows"] = len(rows) - len(rf)
af = A.build_arms(rf)
X["sens_free"] = dict(n_arms=len(af), **headline(A.fit(af)))
rh = [r for r in rows if r["study_id"] != "R014"]
ahu = A.build_arms(rh)
X["sens_hu"] = dict(n_arms=len(ahu), **headline(A.fit(ahu)))
X["maxdev_extra"] = {
    k: max(abs(X[k][kk] - base[kk]) for kk in KEYS)
    for k in ("sens_syr", "sens_highrob", "sens_free", "sens_hu")
}
# Egger
eg = {}
fig, axs = plt.subplots(2, 4, figsize=(12, 6))
axs = axs.ravel()
i = 0
for nd in A.ORDER:
    rr = [r for r in rows if r["node"] == nd]
    by = collections.defaultdict(list)
    bn = collections.defaultdict(list)
    for r in rr:
        h = A.hedges(r)
        if h:
            by[r["study_id"]].append(h)
            n1, n2 = A.num(r["n_ctrl"]), A.num(r["n_res"])
            bn[r["study_id"]].append(math.sqrt((n1 + n2) / (n1 * n2)))
    ys, vs, _ = A.study_aggregate(rr)
    sids = list(by.keys())
    if len(ys) < 10:
        continue
    y = np.array(ys)
    se = np.sqrt(vs)
    sn = np.array([np.mean(bn[s]) for s in sids])

    def egger(p):
        lr = stats.linregress(1 / p, y / p)
        t = lr.intercept / lr.intercept_stderr
        return [lr.intercept, 2 * stats.t.sf(abs(t), len(y) - 2)]

    eg[nd] = dict(k=len(y), se=egger(se), n=egger(sn))
    ax = axs[i]
    i += 1
    ax.scatter(y, se, s=14, color="#2f6db5")
    ax.invert_yaxis()
    ax.set_title(f"{A.NODE_LABEL[nd].split(' (')[0].rstrip('↓')} (k = {len(y)})", fontsize=9)
    mu = A.dl(ys, vs)[0]
    yy = np.linspace(0, se.max() * 1.05, 50)
    ax.plot(mu - 1.96 * yy, yy, "k--", lw=0.7)
    ax.plot(mu + 1.96 * yy, yy, "k--", lw=0.7)
    ax.axvline(mu, color="grey", lw=0.7)
    ax.set_xlabel("Hedges' g", fontsize=8)
    ax.set_ylabel("SE", fontsize=8)
    ax.tick_params(labelsize=7)
for j in range(i, len(axs)):
    axs[j].axis("off")
plt.tight_layout()
plt.savefig("fig/FigS7_funnel.png", dpi=300)
X["egger"] = eg
# misc numbers
X["trunc_hi"] = sum(1 for r in rows if r["x"] is not None and r["x"] >= 1.5)
X["trunc_lo"] = sum(1 for r in rows if r["x"] is not None and r["x"] <= -1)
X["n_x"] = sum(1 for r in rows if r["x"] is not None)
tim = collections.Counter(r["timing"] for r in rows)
X["timing"] = dict(tim)
net = [r for r in rows if r["mem"] is not None]
gs = [A.hedges(r) for r in net]
gs = [g[0] for g in gs if g]
X["g_n"] = len(gs)
X["g_gt5"] = sum(1 for g in gs if abs(g) > 5)
meta = [m for m in R["meta"] if m["stim"] == "all" and m["level"] == "all"]
X["g_k"] = {m["node"]: m["k"] for m in meta}
X["I2"] = [min(m["I2"] for m in meta), max(m["I2"] for m in meta)]
X["g_ci0"] = [m["node"] for m in meta if m["lo"] <= 0]
Q = {(q["stim"], q["time"], q["dose"], q["node"]): q for q in R["queries"]}
X["ahr_P"] = [
    min(Q[k]["Pmod"] for k in Q if k[0] == "allergic" and k[3] == "AHR"),
    max(Q[k]["Pmod"] for k in Q if k[0] == "allergic" and k[3] == "AHR"),
]
X["trialP"] = {
    f"{s}|{t}": Q[(s, t, "low", "SYMPT")]["Pmod"]
    for s in ("allergic", "viral")
    for t in ("preventive", "therapeutic")
}
X["viral_range"] = [
    Q[("viral", "preventive", "low", "VIRUS")]["E"],
    Q[("viral", "preventive", "high", "VIRUS")]["E"],
]
L = json.load(open("out/loso_records.json"))
X["calib_pred"] = float(np.mean([l["p_ev"] for l in L]))
X["calib_obs"] = float(np.mean([l["obs_hi"] for l in L]))
X["diff_ev_marg"] = R["loso"]["BS_bn_ev"] - R["loso"]["BS_marg"]
MR = RB["metric_refits"]
X["rev_only_dev"] = {k: MR["reversal_only"]["headline"][k] - base[k] for k in KEYS}
st = json.load(open("out/results.json"))
print(json.dumps(X, indent=0, default=float)[:6000])
json.dump(X, open("out/extra.json", "w"), default=float, indent=1)
