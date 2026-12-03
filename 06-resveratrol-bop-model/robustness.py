"""Additional analyses requested in internal review (Oct 2026):
 A  agreement between reversal fraction and relative change on the same rows
 B  metric-homogeneous refits (reversal-only, relative-only): headline queries, KER concordance, LOSO
 C  within-study dose-response (same experiment/outcome, >=2 doses)
 D  clinical trials split by formulation (pure RES vs RES + carboxymethyl-beta-glucan)
 E  local vs systemic administration in vivo
Usage: python robustness.py OUTDIR   (analysis.py must be importable; data read from ./data unless BOP_DATA is set)
"""

import sys, json, collections
import numpy as np
import os as _os, sys as _sys

_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import analysis as A

OUT = sys.argv[1]
RNG = np.random.default_rng(2026)
prim = [o for o in A.ALL if o["analysis_set"] == "primary"]
rows = A.build_rows(prim)
res = {}

# ---------------------------------------------------------------- A. metric agreement
pairs = []
for r in rows:
    if r["node"] is None or r["orient"] is None:
        continue
    c, t, u = A.num(r["mean_ctrl"]), A.num(r["mean_res"]), A.num(r["mean_unstim"])
    if None in (c, t, u) or abs(c) < 1e-12 or abs(c - u) < 1e-9 * max(1, abs(c)):
        continue
    s = r["orient"]
    if not ((s == 1 and c > u) or (s == -1 and c < u)):
        continue
    xr = float(np.clip((c - t) / (c - u), -1, 1.5))
    xl = float(np.clip(s * (c - t) / abs(c), -1, 1.5))
    pairs.append(
        (
            r["study_id"],
            r["node"],
            xr,
            xl,
            int(np.argmax(A.fuzzify(xr))),
            int(np.argmax(A.fuzzify(xl))),
        )
    )
xr = np.array([p[2] for p in pairs])
xl = np.array([p[3] for p in pairs])
sr, sl = np.array([p[4] for p in pairs]), np.array([p[5] for p in pairs])
from scipy.stats import spearmanr


def wkappa(a, b, k=4):
    O = np.zeros((k, k))
    for i, j in zip(a, b):
        O[i, j] += 1
    W = np.array([[((i - j) / (k - 1)) ** 2 for j in range(k)] for i in range(k)])
    E = np.outer(O.sum(1), O.sum(0)) / O.sum()
    return 1 - (W * O).sum() / (W * E).sum()


res["metric_agreement"] = dict(
    n_rows=len(pairs),
    n_studies=len({p[0] for p in pairs}),
    spearman=float(spearmanr(xr, xl)[0]),
    median_reversal=float(np.median(xr)),
    median_relative=float(np.median(xl)),
    median_diff_rel_minus_rev=float(np.median(xl - xr)),
    state_exact=float((sr == sl).mean()),
    state_within1=float((abs(sr - sl) <= 1).mean()),
    relative_lower_state=float((sl < sr).mean()),
    relative_higher_state=float((sl > sr).mean()),
    weighted_kappa=float(wkappa(sr, sl)),
)


# ---------------------------------------------------------------- B. metric-homogeneous refits
def ker_table(model, arms):
    out = {}
    for p, c in A.EDGES:
        M = model["ker"][(p, c)] - A.kernel_prior(2.0)
        hi, lo = M[2:].sum(0), M[:2].sum(0)
        n = sum(1 for a in arms if p in a["nodes"] and c in a["nodes"])
        out[f"{p}->{c}"] = dict(
            n_arms=n,
            hi=float(hi[2:].sum() / hi.sum()) if hi.sum() > 1e-9 else None,
            lo=float(lo[2:].sum() / lo.sum()) if lo.sum() > 1e-9 else None,
        )
    return out


def headline(m):
    out = {}
    for cfg, nd in (
        (("allergic", "preventive", "mid"), "CELLS"),
        (("allergic", "preventive", "mid"), "AHR"),
        (("allergic", "therapeutic", "mid"), "AHR"),
        (("viral", "preventive", "mid"), "VIRUS"),
        (("viral", "preventive", "mid"), "CYTO"),
    ):
        P = A.propagate(m, cfg)[nd]
        out[f"{cfg[0]}|{cfg[1]}|{cfg[2]}|{nd}"] = None if P is None else A.summ(P)[0]
    return out


def loso_brier(arms):
    recs = []
    for sid in sorted({a["study"] for a in arms}):
        train = [a for a in arms if a["study"] != sid]
        test = [a for a in arms if a["study"] == sid]
        m = A.fit(train)
        for a in test:
            for nd in A.OUTCOME_NODES:
                if nd not in a["nodes"]:
                    continue
                obs = a["nodes"][nd]
                evid = {p: a["nodes"][p] for p in A.PARENTS[nd] if p in a["nodes"]}
                pb = np.zeros(4)
                pe = np.zeros(4)
                pd = np.zeros(4)
                for cfg, f in A.ctx_weights(a).items():
                    Pb = A.propagate(m, cfg)
                    b = Pb[nd] if Pb[nd] is not None else m["marg"][nd]
                    pb += f * b
                    pd += f * A.direct(m, nd, cfg)
                    Pe = A.propagate(m, cfg, evidence=evid) if evid else Pb
                    pe += f * (Pe[nd] if Pe[nd] is not None else m["marg"][nd])
                bs = lambda p: float(((p - obs) ** 2).sum())
                recs.append(
                    dict(
                        study=sid,
                        has_parent=bool(evid),
                        marg=bs(m["marg"][nd]),
                        ctx=bs(pd),
                        bn=bs(pb),
                        ev=bs(pe),
                    )
                )

    def agg(L):
        if not L:
            return None
        o = dict(
            n=len(L),
            n_studies=len({x["study"] for x in L}),
            **{k: float(np.mean([x[k] for x in L])) for k in ("marg", "ctx", "bn", "ev")},
        )
        st = sorted({x["study"] for x in L})
        by = collections.defaultdict(list)
        for x in L:
            by[x["study"]].append(x)
        d = []
        for _ in range(1000):
            s = RNG.choice(st, len(st))
            LL = [x for q in s for x in by[q]]
            d.append(np.mean([x["ev"] - x["marg"] for x in LL]))
        o["diff_ev_marg_ci"] = [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))]
        return o

    return dict(all=agg(recs), with_parent=agg([x for x in recs if x["has_parent"]]))


variants = {"all_metrics": None, "reversal_only": {"reversal"}, "relative_only": {"relative"}}
res["metric_refits"] = {}
for name, filt in variants.items():
    arms = A.build_arms(rows, metric_filter=filt)
    m = A.fit(arms)
    res["metric_refits"][name] = dict(
        n_arms=len(arms),
        n_studies=len({a["study"] for a in arms}),
        headline=headline(m),
        ker=ker_table(m, arms),
        loso=loso_brier(arms),
    )

# ---------------------------------------------------------------- C. within-study dose-response
groups = collections.defaultdict(list)
for r in rows:
    if r["x"] is None or r["dose_std"] is None:
        continue
    key = (
        r["study_id"],
        r["experiment"],
        r["level"],
        r["outcome"],
        r["matrix"],
        r["unit"],
        r["route"],
        r["timing"],
        r["stimulus"],
    )
    groups[key].append(r)
dr = []
for key, L in groups.items():
    ds = sorted({r["dose_std"] for r in L})
    if len(ds) < 2:
        continue
    lo = [r for r in L if r["dose_std"] == ds[0]]
    hi = [r for r in L if r["dose_std"] == ds[-1]]
    dr.append(
        dict(
            study=key[0],
            level=key[2],
            node=L[0]["node"],
            outcome=key[3],
            n_doses=len(ds),
            dose_lo=ds[0],
            dose_hi=ds[-1],
            ratio=ds[-1] / ds[0] if ds[0] > 0 else None,
            x_lo=float(np.mean([r["x"] for r in lo])),
            x_hi=float(np.mean([r["x"] for r in hi])),
        )
    )
for d in dr:
    d["diff"] = d["x_hi"] - d["x_lo"]


def dr_summary(L):
    if not L:
        return None
    diffs = np.array([d["diff"] for d in L])
    st = sorted({d["study"] for d in L})
    by = collections.defaultdict(list)
    for d in L:
        by[d["study"]].append(d["diff"])
    study_means = np.array([np.mean(by[s]) for s in st])
    boot = []
    for _ in range(2000):
        s = RNG.choice(len(st), len(st))
        boot.append(study_means[s].mean())
    return dict(
        n_comparisons=len(L),
        n_studies=len(st),
        median_diff=float(np.median(diffs)),
        prop_hi_better=float((diffs > 0.05).mean()),
        prop_lo_better=float((diffs < -0.05).mean()),
        mean_of_study_means=float(study_means.mean()),
        ci=[float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
        studies_positive=int((study_means > 0).sum()),
    )


res["within_study_dose"] = dict(
    all=dr_summary(dr),
    in_vivo=dr_summary([d for d in dr if d["level"] == "in_vivo"]),
    in_vitro=dr_summary([d for d in dr if d["level"] in ("in_vitro", "ex_vivo")]),
)
json.dump(dr, open(f"{OUT}/within_study_dose.json", "w"), default=float)

# ---------------------------------------------------------------- D. clinical split
clin = [o for o in A.ALL if o["analysis_set"] == "sensitivity" and o["level"] == "clinical"]
split = {}
for grp, ids in (("pure_RES", {"R077"}), ("RES_CMG", None)):
    R = [o for o in clin if (o["study_id"] in ids if ids else o["study_id"] != "R077")]
    inc_good = lambda o: "sf-36" in o["outcome"].lower()
    good = [
        o
        for o in R
        if (o["direction"] == "decrease") != inc_good(o)
        and o["direction"] in ("decrease", "increase")
    ]
    split[grp] = dict(
        trials=len({o["study_id"] for o in R}),
        outcomes=len(R),
        favour=len(good),
        favour_sig=sum(1 for o in good if o["significance"] == "sig"),
        paediatric_trials=len(
            {o["study_id"] for o in R if A.STUDIES[o["study_id"]]["age_group"] == "children"}
        ),
    )
res["clinical_split"] = split

# ---------------------------------------------------------------- E. route
route = {}
for rc in ("systemic", "local", "in_vitro"):
    xs = [r["x"] for r in rows if r["route_ctx"] == rc and r["x"] is not None]
    route[rc] = dict(
        rows=len(xs),
        studies=len({r["study_id"] for r in rows if r["route_ctx"] == rc and r["x"] is not None}),
        median=float(np.median(xs)) if xs else None,
        q1=float(np.percentile(xs, 25)) if xs else None,
        q3=float(np.percentile(xs, 75)) if xs else None,
    )
res["route"] = route
# local in vivo doses actually administered (to contrast with systemic HED)
loc = sorted(
    {
        (r["study_id"], r["route"], r["res_dose"], r["res_dose_unit"])
        for r in rows
        if r["route_ctx"] == "local"
    }
)
res["local_arms"] = [list(x) for x in loc]

json.dump(res, open(f"{OUT}/robustness.json", "w"), indent=1, default=float)
print(
    json.dumps(
        {k: v for k, v in res.items() if k not in ("metric_refits", "local_arms")},
        indent=1,
        default=float,
    )
)
for k, v in res["metric_refits"].items():
    print(
        k,
        v["n_arms"],
        v["n_studies"],
        {a: round(b, 3) if b is not None else None for a, b in v["headline"].items()},
    )
    print(
        "  LOSO",
        {
            a: (round(b, 3) if isinstance(b, float) else b)
            for a, b in (v["loso"]["all"] or {}).items()
        },
    )
    print(
        "  LOSO parent",
        {
            a: (round(b, 3) if isinstance(b, float) else b)
            for a, b in (v["loso"]["with_parent"] or {}).items()
        },
    )
