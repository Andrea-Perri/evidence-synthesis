"""Fuzzy-Bayesian beneficial outcome pathway (BOP) model of resveratrol in allergic/viral airway inflammation.
Usage: python analysis.py OUTDIR   (BOP_DATA env var = folder with studies.csv and outcomes.csv; default ./data)
"""

import os
import csv, json, math, re, sys, collections
import numpy as np

DATA = os.environ.get("BOP_DATA", os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
OUT = (
    sys.argv[1]
    if (__name__ == "__main__" and len(sys.argv) > 1)
    else os.environ.get("BOP_OUT", "out")
)
RNG = np.random.default_rng(2026)


def num(x):
    try:
        v = float(str(x).replace(",", ".").strip())
        return v if math.isfinite(v) else None
    except Exception:
        return None


STUDIES = {s["study_id"]: s for s in csv.DictReader(open(f"{DATA}/studies.csv", encoding="utf-8"))}
ALL = list(csv.DictReader(open(f"{DATA}/outcomes.csv", encoding="utf-8")))

# ------------------------------------------------------------------ node map
NODE_OF_DOMAIN = {
    "SIRT1_axis": "SIRT1",
    "oxidative_stress": "OXID",
    "NFkB_MAPK": "NFKB",
    "viral_load": "VIRUS",
    "Th2_cytokine": "TH2",
    "alarmin": "CYTO",
    "proinflammatory_cytokine": "CYTO",
    "Th1_Th17_cytokine": "CYTO",
    "mast_cell_degranulation": "MAST",
    "IgE_antibody": "IGE",
    "inflammatory_cells": "CELLS",
    "histology_inflammation": "HISTO",
    "mucus_goblet": "MUCUS",
    "remodeling": "REMOD",
    "AHR": "AHR",
    "symptoms_clinical": "SYMPT",
    "Treg_IL10": "TREG",
}
NODE_LABEL = {
    "SIRT1": "SIRT1/AMPK activation",
    "OXID": "Redox balance (ROS↓, Nrf2/antioxidants↑)",
    "NFKB": "NF-κB/MAPK inhibition",
    "VIRUS": "Viral replication↓",
    "TH2": "Th2 cytokines↓",
    "CYTO": "Pro-inflammatory cytokines/alarmins↓",
    "MAST": "Mast-cell/eosinophil degranulation↓",
    "TREG": "Treg/IL-10 restoration",
    "IGE": "IgE sensitisation↓",
    "CELLS": "Airway inflammatory cells↓",
    "HISTO": "Histological inflammation↓",
    "MUCUS": "Goblet-cell metaplasia/mucus↓",
    "REMOD": "Airway remodelling↓",
    "AHR": "Airway hyper-responsiveness↓",
    "SYMPT": "Symptoms/clinical signs↓",
}
# a-priori DAG (expert-defined, literature mechanism); edges parent -> child
EDGES = [
    ("SIRT1", "NFKB"),
    ("OXID", "NFKB"),
    ("SIRT1", "OXID"),
    ("NFKB", "CYTO"),
    ("VIRUS", "CYTO"),
    ("NFKB", "TH2"),
    ("CYTO", "TH2"),
    ("TH2", "IGE"),
    ("IGE", "MAST"),
    ("TH2", "CELLS"),
    ("CYTO", "CELLS"),
    ("MAST", "CELLS"),
    ("TREG", "TH2"),
    ("TH2", "MUCUS"),
    ("TH2", "REMOD"),
    ("CELLS", "HISTO"),
    ("CELLS", "REMOD"),
    ("CELLS", "AHR"),
    ("MUCUS", "AHR"),
    ("REMOD", "AHR"),
    ("HISTO", "SYMPT"),
    ("AHR", "SYMPT"),
    ("VIRUS", "SYMPT"),
]
ROOTS = ["SIRT1", "TREG", "VIRUS"]  # nodes with only context parents
ORDER = [
    "SIRT1",
    "TREG",
    "VIRUS",
    "OXID",
    "NFKB",
    "CYTO",
    "TH2",
    "IGE",
    "MAST",
    "CELLS",
    "MUCUS",
    "HISTO",
    "REMOD",
    "AHR",
    "SYMPT",
]
LAYER = {
    "SIRT1": "MIE",
    "OXID": "KE-molecular",
    "NFKB": "KE-molecular",
    "VIRUS": "MIE",
    "TREG": "KE-cellular",
    "TH2": "KE-cellular",
    "CYTO": "KE-cellular",
    "MAST": "KE-cellular",
    "IGE": "KE-tissue",
    "CELLS": "KE-tissue",
    "HISTO": "KE-tissue",
    "MUCUS": "KE-tissue",
    "REMOD": "KE-organ",
    "AHR": "BO-organ",
    "SYMPT": "BO-organism",
}
PARENTS = collections.defaultdict(list)
for a, b in EDGES:
    PARENTS[b].append(a)
OUTCOME_NODES = ["VIRUS", "TH2", "CYTO", "IGE", "CELLS", "HISTO", "MUCUS", "REMOD", "AHR", "SYMPT"]

# ------------------------------------------------------------------ benefit orientation
INC_GOOD = re.compile(
    r"\b(SOD|superoxide dismutase|GSH|glutathione|catalase|CAT\b|GPX|GSH-Px|T-AOC|antioxidant capacity|Nrf2|HO-1|NQO1|GPX4)",
    re.I,
)
DEC_GOOD_OX = re.compile(
    r"(ROS|MDA|malond|H2O2|iNOS|nitration|Keap|ACSL4|Fe2|8-OH|8-oxo|isoprost|PARP|p47phox|DCF|DHE|NOX)",
    re.I,
)


def orientation(o):
    """+1 if a decrease is beneficial, -1 if an increase is beneficial, None if ambiguous (excluded from network)."""
    d, out = o["outcome_domain"], o["outcome"]
    if d in (
        "Th2_cytokine",
        "proinflammatory_cytokine",
        "alarmin",
        "mast_cell_degranulation",
        "viral_load",
        "histology_inflammation",
        "mucus_goblet",
        "inflammatory_cells",
    ):
        return 1
    if d == "IgE_antibody":
        return None if re.search(r"IgG2a", out) else 1
    if d == "Th1_Th17_cytokine":
        return 1 if re.search(r"IL-17|IL-23|IL-22", out) else None
    if d == "Treg_IL10" or d == "SIRT1_axis":
        return -1
    if d == "oxidative_stress":
        if re.search(r"Keap", out, re.I):
            return 1
        if INC_GOOD.search(out):
            return -1
        if DEC_GOOD_OX.search(out):
            return 1
        return None
    if d == "NFkB_MAPK":
        return -1 if "SARM" in out else 1
    if d == "remodeling":
        return -1 if re.search(r"E-cadherin", out) else 1
    if d == "AHR":
        if re.search(r"compliance|Cdyn|mean volume|respiratory frequency", out, re.I):
            return -1 if re.search(r"compliance|Cdyn", out, re.I) else None
        return 1
    if d == "symptoms_clinical":
        if re.search(r"body weight|survival", out, re.I):
            return -1
        if re.search(r"minute volume|respiratory frequency|temperature", out, re.I):
            return None
        return 1
    return None


# ------------------------------------------------------------------ fuzzy encoding
STATES = ["none", "small", "moderate", "large"]
PEAKS = np.array(
    [0.0, 0.25, 0.5, 0.8]
)  # fraction of the stimulus-induced change reversed (or fractional improvement)
CENTROID = np.array([0.0, 0.25, 0.5, 0.85])


def fuzzify(x):
    """Ruspini triangular partition on the benefit scale x (fraction)."""
    m = np.zeros(4)
    if x <= PEAKS[0]:
        m[0] = 1
        return m
    if x >= PEAKS[-1]:
        m[-1] = 1
        return m
    for i in range(3):
        a, b = PEAKS[i], PEAKS[i + 1]
        if a <= x <= b:
            t = (x - a) / (b - a)
            m[i] = 1 - t
            m[i + 1] = t
            return m
    return m


QUAL = {  # membership for rows with direction/significance only (expert-specified, vague)
    ("benefit", "sig"): np.array([0.0, 0.25, 0.5, 0.25]),
    ("benefit", "ns"): np.array([0.4, 0.5, 0.1, 0.0]),
    ("benefit", "NR"): np.array([0.2, 0.4, 0.3, 0.1]),
    ("none", None): np.array([0.85, 0.15, 0, 0]),
    ("harm", None): np.array([1.0, 0, 0, 0]),
}


def benefit_value(o, s):
    """Returns (x, metric) with x = benefit-oriented fraction; metric 'reversal' or 'relative'."""
    c, r, u = num(o["mean_ctrl"]), num(o["mean_res"]), num(o["mean_unstim"])
    if c is None or r is None:
        return None, None
    if u is not None and abs(c - u) > 1e-9 * max(1, abs(c)):
        # disease window must point in the pathological direction for the reversal to be interpretable
        patho_dir_ok = (s == 1 and c > u) or (s == -1 and c < u)
        if patho_dir_ok:
            x = (c - r) / (c - u)
            return float(np.clip(x, -1.0, 1.5)), "reversal"
    if abs(c) < 1e-12:
        return None, None
    x = s * (c - r) / abs(c)
    return float(np.clip(x, -1.0, 1.5)), "relative"


def qual_membership(o, s):
    dirn, sig = o["direction"], o["significance"]
    good = (dirn == "decrease" and s == 1) or (dirn == "increase" and s == -1)
    bad = (dirn == "increase" and s == 1) or (dirn == "decrease" and s == -1)
    if good:
        return QUAL[("benefit", sig if sig in ("sig", "ns") else "NR")]
    if bad:
        return QUAL[("harm", None)]
    return QUAL[("none", None)]


# ------------------------------------------------------------------ context
KM = {"mouse": 3, "rat": 6, "pig": 35, "guinea_pig": 8}  # FDA 2005 Km (mini-pig used for pig)
KM_ADULT, KM_CHILD = 37, 25


def mgkg(o):
    """Administered dose in mg/kg (in vivo) or µM (in vitro/ex vivo); returns (value, kind)."""
    d, u, sp = num(o["res_dose"]), o["res_dose_unit"], o["species"]
    if d is None:
        return None, None
    if o["level"] in ("in_vitro", "ex_vivo"):
        if u in ("µM", "uM"):
            return d, "uM"
        if u in ("ug/mL", "µg/mL"):
            return d / 228.24 * 1000, "uM"
        if u == "mg/mL":
            return d / 228.24 * 1e6, "uM"
        return None, None
    if u in ("mg/kg", "mg/kg/day"):
        return d, "mgkg"
    if u in ("ug/mouse", "µg/mouse per administration", "µg per instillation"):
        return d / 1000 / 0.02, "mgkg"
    if u == "% of diet":  # rodent food intake ≈ 0.05 g/g/day for rats (assumption)
        return d / 100 * 50000 if sp == "rat" else d / 100 * 150000, "mgkg"
    if u == "mg/day" and sp == "rat":
        return d / 0.25, "mgkg"
    return None, None


def systemic(route):
    return route in ("ip", "oral_gavage", "diet", "sc")


def timing_ctx(t):
    if t in ("prophylactic", "co-treatment", "pretreatment_in_vitro"):
        return "preventive"
    if t == "therapeutic":
        return "therapeutic"
    return None


# ------------------------------------------------------------------ build row table
def build_rows(rowset):
    rows = []
    for o in rowset:
        node = NODE_OF_DOMAIN.get(o["outcome_domain"])
        s = orientation(o)
        rec = dict(o)
        rec["node"] = node
        rec["orient"] = s
        dose, kind = mgkg(o)
        rec["dose_std"] = dose
        rec["dose_kind"] = kind
        rec["hed_adult"] = (
            dose * KM[o["species"]] / KM_ADULT if (kind == "mgkg" and o["species"] in KM) else None
        )
        rec["hed_child"] = (
            dose * KM[o["species"]] / KM_CHILD if (kind == "mgkg" and o["species"] in KM) else None
        )
        rec["time_ctx"] = timing_ctx(o["timing"])
        rec["route_ctx"] = (
            "in_vitro"
            if o["level"] in ("in_vitro", "ex_vivo")
            else (
                "systemic"
                if systemic(o["route"])
                else ("local" if o["route"] in ("intranasal", "inhaled", "topical_nasal") else None)
            )
        )
        x = metric = None
        mem = None
        if node and s is not None:
            x, metric = benefit_value(o, s)
            if x is not None:
                mem = fuzzify(x)
            else:
                mem = qual_membership(o, s)
                metric = "qualitative"
        rec["x"] = x
        rec["metric"] = metric
        rec["mem"] = mem
        rows.append(rec)
    return rows


def dose_band(r):
    """low/mid/high: in vitro by µM; in vivo by adult HED (systemic) or administered mg/kg (local)."""
    if r["dose_kind"] == "uM":
        v = r["dose_std"]
        return "low" if v <= 10 else ("mid" if v < 50 else "high")
    if r["dose_kind"] == "mgkg":
        if r["route_ctx"] == "systemic":
            v = r["hed_adult"]
            return (
                "low" if v < 1.0 else ("mid" if v <= 4.0 else "high")
            )  # ≈ mouse <12, 12–49, >49 mg/kg
        v = r["dose_std"]
        return "low" if v < 1.0 else ("mid" if v <= 10 else "high")
    return None


def quality(sid):
    s = STUDIES[sid]
    k = sum(
        1
        for f in ("randomization", "blinding", "sample_size_calc")
        if s[f].lower().startswith("yes")
    )
    return 0.5 + 0.5 * k / 3, k


# ------------------------------------------------------------------ arms (unit of analysis for the network)
def build_arms(rows, use_quality=True, metric_filter=None):
    arms = collections.OrderedDict()
    for r in rows:
        if r["mem"] is None:
            continue
        if metric_filter and r["metric"] not in metric_filter:
            continue
        stim = r["stimulus_category"]
        form = "nanoparticle" if "formulation=Res NPs" in (r.get("notes") or "") else "free"
        key = (
            r["study_id"],
            stim,
            r["level"],
            r["species"],
            r["res_dose"],
            r["res_dose_unit"],
            r["route"],
            r["timing"],
            form,
        )
        a = arms.setdefault(
            key,
            {
                "study": r["study_id"],
                "stim": stim,
                "level": r["level"],
                "time": r["time_ctx"],
                "dose": dose_band(r),
                "route": r["route_ctx"],
                "nodes": collections.defaultdict(list),
                "n": [],
            },
        )
        n = (num(r["n_ctrl"]) or 0) + (num(r["n_res"]) or 0)
        a["n"].append(n if n > 0 else 6)
        a["nodes"][r["node"]].append(r["mem"])
    out = []
    for key, a in arms.items():
        q, _ = quality(a["study"]) if use_quality else (1.0, 0)
        n = float(np.median(a["n"]))
        w = q * math.sqrt(n) / math.sqrt(12)  # precision weight relative to n=12 (6+6)
        nodes = {k: np.mean(v, axis=0) for k, v in a["nodes"].items()}
        out.append(dict(a, nodes=nodes, w=w, q=q, nrows={k: len(v) for k, v in a["nodes"].items()}))
    return out


# ------------------------------------------------------------------ learning
def kernel_prior(A):
    K = np.array(
        [
            [1.0 if i == j else (0.5 if abs(i - j) == 1 else 0.25) for j in range(4)]
            for i in range(4)
        ]
    )
    return A * K / K.sum(axis=1, keepdims=True)


CTX_STIM = ["allergic", "viral"]
CTX_TIME = ["preventive", "therapeutic"]
CTX_DOSE = ["low", "mid", "high"]
CONFIGS = [(s, t, d) for s in CTX_STIM for t in CTX_TIME for d in CTX_DOSE]


def ctx_weights(a):
    """fractional assignment of an arm to context configurations (missing -> spread)."""
    S = [a["stim"]] if a["stim"] in CTX_STIM else CTX_STIM
    T = [a["time"]] if a["time"] in CTX_TIME else CTX_TIME
    D = [a["dose"]] if a["dose"] in CTX_DOSE else CTX_DOSE
    f = 1.0 / (len(S) * len(T) * len(D))
    return {(s, t, d): f for s in S for t in T for d in D}


def fit(arms, A_ker=2.0, A_ctx=2.0, prior="kernel"):
    model = {"marg": {}, "ctx": {}, "ker": {}, "ess": {}, "A_ctx": A_ctx}
    for node in ORDER:
        tot = np.zeros(4)
        for a in arms:
            if node in a["nodes"]:
                tot += a["w"] * a["nodes"][node]
        model["marg"][node] = (tot + 1.0) / (tot + 1.0).sum()
        # context-conditional CPT with empirical-Bayes shrinkage to the node marginal
        alpha0 = A_ctx * model["marg"][node]
        cpt = {}
        for cfg in CONFIGS:
            c = np.zeros(4)
            for a in arms:
                if node in a["nodes"]:
                    f = ctx_weights(a).get(cfg, 0)
                    if f:
                        c += f * a["w"] * a["nodes"][node]
            cpt[cfg] = alpha0 + c
        model["ctx"][node] = cpt
    for p, c in EDGES:
        C = np.zeros((4, 4))
        ess = 0.0
        for a in arms:
            if p in a["nodes"] and c in a["nodes"]:
                C += a["w"] * np.outer(a["nodes"][p], a["nodes"][c])
                ess += a["w"]
        pri = kernel_prior(A_ker) if prior == "kernel" else np.full((4, 4), A_ker / 4)
        model["ker"][(p, c)] = pri + C
        model["ess"][(p, c)] = ess
    return model


def dir_mean(a):
    return a / a.sum(axis=-1, keepdims=True)


LEAK = True


def propagate(model, cfg, evidence=None, sample=False, leak=None):
    """forward propagation; root nodes from context CPT; children via linear opinion pool of parent KERs
    (weights ∝ evidence + 1). Soft evidence clamps a node's distribution."""
    evidence = evidence or {}
    P = {}
    draw = (lambda a: RNG.dirichlet(a)) if sample else (lambda a: a / a.sum())
    for node in ORDER:
        if node in evidence:
            P[node] = evidence[node]
            continue
        pars = [p for p in PARENTS[node] if not (p == "VIRUS" and cfg[0] != "viral")]
        if node == "VIRUS" and cfg[0] != "viral":
            P[node] = None
            continue
        if not pars or node in ROOTS:
            P[node] = draw(model["ctx"][node][cfg])
            continue
        mix = np.zeros(4)
        wsum = 0
        for p in pars:
            if P.get(p) is None:
                continue
            M = model["ker"][(p, node)]
            T = np.array([draw(M[i]) for i in range(4)]) if sample else dir_mean(M)
            w = model["ess"][(p, node)] + 1.0
            mix += w * (P[p] @ T)
            wsum += w
        if LEAK if leak is None else leak:
            a = model["ctx"][node][cfg]
            w = (
                a.sum() - model["A_ctx"]
            )  # context-specific evidence for this node (leak / unmodelled pathways)
            if w > 0:
                mix += w * draw(a)
                wsum += w
        P[node] = mix / wsum
    return P


def direct(model, node, cfg, sample=False):
    a = model["ctx"][node][cfg]
    return RNG.dirichlet(a) if sample else a / a.sum()


def summ(p):  # expected reversal (centroid defuzzification) and P(>= moderate)
    return float(p @ CENTROID), float(p[2] + p[3])


# ------------------------------------------------------------------ meta-analysis (Hedges' g, benefit-oriented)
def hedges(r):
    c, t = num(r["mean_ctrl"]), num(r["mean_res"])
    n1, n2 = num(r["n_ctrl"]), num(r["n_res"])
    s1, s2 = num(r["disp_ctrl"]), num(r["disp_res"])
    if None in (c, t, n1, n2, s1, s2) or r["orient"] is None or n1 < 2 or n2 < 2:
        return None
    if r["disp_type"] == "SEM":
        s1, s2 = s1 * math.sqrt(n1), s2 * math.sqrt(n2)
    elif r["disp_type"] != "SD":
        return None
    sp = math.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2))
    if sp <= 0:
        return None
    d = r["orient"] * (c - t) / sp
    J = 1 - 3 / (4 * (n1 + n2) - 9)
    g = J * d
    v = (n1 + n2) / (n1 * n2) + g**2 / (2 * (n1 + n2))
    return g, v


def dl(ys, vs):
    ys, vs = np.array(ys), np.array(vs)
    k = len(ys)
    w = 1 / vs
    mu_f = (w * ys).sum() / w.sum()
    Q = (w * (ys - mu_f) ** 2).sum()
    df = k - 1
    C = w.sum() - (w**2).sum() / w.sum()
    tau2 = max(0.0, (Q - df) / C) if k > 1 else 0.0
    ws = 1 / (vs + tau2)
    mu = (ws * ys).sum() / ws.sum()
    se = math.sqrt(1 / ws.sum())
    I2 = max(0.0, (Q - df) / Q) * 100 if Q > 0 and k > 1 else 0.0
    return mu, mu - 1.96 * se, mu + 1.96 * se, tau2, I2, k


def study_aggregate(rows, rho=0.5):
    """one effect per study (composite of dependent rows, assumed correlation rho)."""
    by = collections.defaultdict(list)
    for r in rows:
        h = hedges(r)
        if h:
            by[r["study_id"]].append(h)
    ys, vs = [], []
    for sid, L in by.items():
        g = np.array([x[0] for x in L])
        v = np.array([x[1] for x in L])
        m = len(L)
        sd = np.sqrt(v)
        V = (v.sum() + rho * (np.outer(sd, sd).sum() - v.sum())) / m**2
        ys.append(g.mean())
        vs.append(V)
    return ys, vs, sum(len(L) for L in by.values())


# ================================================================== RUN
def main():
    os.makedirs(OUT, exist_ok=True)
    prim = [o for o in ALL if o["analysis_set"] == "primary"]
    rows = build_rows(prim)
    json.dump({"n_primary": len(prim)}, open(f"{OUT}/meta.json", "w"))
    res = {}
    # ---- descriptives
    sids = sorted({r["study_id"] for r in rows})
    res["n_studies"] = len(sids)
    res["n_rows"] = len(rows)
    res["by_level_rows"] = dict(collections.Counter(r["level"] for r in rows))
    res["by_level_studies"] = {
        l: len({r["study_id"] for r in rows if r["level"] == l})
        for l in ("in_vitro", "ex_vivo", "in_vivo")
    }
    res["by_stim_studies"] = {
        s: len({r["study_id"] for r in rows if r["stimulus_category"] == s})
        for s in ("allergic", "viral", "mixed")
    }
    res["by_stim_rows"] = dict(collections.Counter(r["stimulus_category"] for r in rows))
    res["by_species_rows"] = dict(collections.Counter(r["species"] for r in rows))
    res["by_timing_rows"] = dict(collections.Counter(r["timing"] for r in rows))
    res["by_route_rows"] = dict(collections.Counter(r["route"] for r in rows))
    res["data_source"] = dict(collections.Counter(r["data_source"] for r in rows))
    res["years"] = [
        min(int(STUDIES[s]["year"]) for s in sids),
        max(int(STUDIES[s]["year"]) for s in sids),
    ]
    res["stim_detail"] = dict(collections.Counter(r["stimulus"] for r in rows).most_common(25))
    res["quality_k"] = dict(collections.Counter(quality(s)[1] for s in sids))
    for f in ("randomization", "blinding", "sample_size_calc"):
        res["q_" + f] = sum(1 for s in sids if STUDIES[s][f].lower().startswith("yes"))
    res["age_juvenile_studies"] = sum(1 for s in sids if STUDIES[s]["age_group"] == "juvenile")
    res["sex"] = dict(collections.Counter(STUDIES[s]["sex"] for s in sids))
    net = [r for r in rows if r["mem"] is not None]
    res["net_rows"] = len(net)
    res["net_studies"] = len({r["study_id"] for r in net})
    res["metric"] = dict(collections.Counter(r["metric"] for r in net))
    res["excluded_from_net"] = dict(
        collections.Counter(
            (r["outcome_domain"] if r["node"] is None else "ambiguous_orientation")
            for r in rows
            if r["mem"] is None
        )
    )
    res["direction_net"] = {}
    for r in net:
        good = (r["direction"] == "decrease" and r["orient"] == 1) or (
            r["direction"] == "increase" and r["orient"] == -1
        )
        bad = (r["direction"] == "increase" and r["orient"] == 1) or (
            r["direction"] == "decrease" and r["orient"] == -1
        )
        k = "beneficial" if good else ("adverse" if bad else "no_change")
        res["direction_net"][k] = res["direction_net"].get(k, 0) + 1
    res["sig_beneficial"] = sum(
        1
        for r in net
        if r["significance"] == "sig"
        and (
            (r["direction"] == "decrease" and r["orient"] == 1)
            or (r["direction"] == "increase" and r["orient"] == -1)
        )
    )

    # ---- node table
    nodetab = []
    for nd in ORDER:
        R = [r for r in net if r["node"] == nd]
        xs = [r["x"] for r in R if r["x"] is not None]
        nodetab.append(
            dict(
                node=nd,
                label=NODE_LABEL[nd],
                layer=LAYER[nd],
                rows=len(R),
                studies=len({r["study_id"] for r in R}),
                allergic=len({r["study_id"] for r in R if r["stimulus_category"] == "allergic"}),
                viral=len({r["study_id"] for r in R if r["stimulus_category"] == "viral"}),
                in_vitro=len({r["study_id"] for r in R if r["level"] in ("in_vitro", "ex_vivo")}),
                in_vivo=len({r["study_id"] for r in R if r["level"] == "in_vivo"}),
                median_x=float(np.median(xs)) if xs else None,
                q1=float(np.percentile(xs, 25)) if xs else None,
                q3=float(np.percentile(xs, 75)) if xs else None,
                n_x=len(xs),
            )
        )
    res["nodes"] = nodetab

    # ---- meta-analysis per node x stimulus
    meta = []
    for nd in ORDER:
        for st in ("all", "allergic", "viral"):
            R = [
                r
                for r in rows
                if r["node"] == nd
                and r["orient"] is not None
                and (st == "all" or r["stimulus_category"] == st)
            ]
            for lev in ("all", "in_vitro", "in_vivo"):
                RR = [
                    r
                    for r in R
                    if lev == "all"
                    or (
                        r["level"] in ("in_vitro", "ex_vivo")
                        if lev == "in_vitro"
                        else r["level"] == "in_vivo"
                    )
                ]
                ys, vs, nr = study_aggregate(RR)
                if len(ys) >= 2:
                    mu, lo, hi, t2, I2, k = dl(ys, vs)
                    meta.append(
                        dict(
                            node=nd,
                            stim=st,
                            level=lev,
                            k=k,
                            rows=nr,
                            g=mu,
                            lo=lo,
                            hi=hi,
                            tau2=t2,
                            I2=I2,
                        )
                    )
    res["meta"] = meta
    hg = [hedges(r) for r in rows if r["node"]]
    hg = [h for h in hg if h]
    res["n_g_rows"] = len(hg)
    res["g_abs_gt5"] = sum(1 for h in hg if abs(h[0]) > 5)

    # ---- dose translation
    dose = []
    for r in rows:
        if r["level"] == "in_vivo" and r["dose_kind"] == "mgkg":
            dose.append(
                (
                    r["study_id"],
                    r["species"],
                    r["route"],
                    r["route_ctx"],
                    r["dose_std"],
                    r["hed_adult"],
                    r["hed_child"],
                )
            )
    arms_d = sorted(set(dose))
    res["dose_arms"] = len(arms_d)
    sys_arms = [d for d in arms_d if d[3] == "systemic"]
    res["dose_systemic_arms"] = len(sys_arms)
    if sys_arms:
        a = np.array([d[4] for d in sys_arms])
        h = np.array([d[5] for d in sys_arms])
        c = np.array([d[6] for d in sys_arms])
        res["dose_animal_median"] = float(np.median(a))
        res["dose_animal_range"] = [float(a.min()), float(a.max())]
        res["hed_adult_median"] = float(np.median(h))
        res["hed_adult_range"] = [float(h.min()), float(h.max())]
        res["hed_child_median"] = float(np.median(c))
        res["hed_child_range"] = [float(c.min()), float(c.max())]
        res["child20kg_mgday_median"] = float(np.median(c) * 20)
        res["child20kg_mgday_iqr"] = [
            float(np.percentile(c, 25) * 20),
            float(np.percentile(c, 75) * 20),
        ]
    vit = sorted({(r["study_id"], r["dose_std"]) for r in rows if r["dose_kind"] == "uM"})
    v = np.array([x[1] for x in vit])
    res["invitro_arms"] = len(vit)
    res["invitro_median_uM"] = float(np.median(v))
    res["invitro_range"] = [float(v.min()), float(v.max())]
    res["invitro_le_2.4"] = int((v <= 2.4).sum())
    res["invitro_le_10"] = int((v <= 10).sum())
    res["invitro_studies_min_le_10"] = len({s for s, d in vit if d <= 10})
    res["invitro_studies"] = len({s for s, d in vit})
    json.dump(arms_d, open(f"{OUT}/dose_arms.json", "w"))
    json.dump(vit, open(f"{OUT}/invitro_conc.json", "w"))

    # ---- network
    arms = build_arms(rows)
    res["n_arms"] = len(arms)
    res["arms_by_stim"] = dict(collections.Counter(a["stim"] for a in arms))
    res["arms_ctx_missing"] = {
        "time": sum(1 for a in arms if a["time"] is None),
        "dose": sum(1 for a in arms if a["dose"] is None),
    }
    model = fit(arms)
    res["ker"] = [
        dict(
            parent=p,
            child=c,
            ess=model["ess"][(p, c)],
            n_arms=sum(1 for a in arms if p in a["nodes"] and c in a["nodes"]),
            n_studies=len({a["study"] for a in arms if p in a["nodes"] and c in a["nodes"]}),
            cpt=dir_mean(model["ker"][(p, c)]).round(3).tolist(),
            # concordance: P(child>=moderate | parent>=moderate) vs P(child>=moderate | parent<=small)
        )
        for p, c in EDGES
    ]
    for k in res["ker"]:
        M = model["ker"][(k["parent"], k["child"])] - kernel_prior(2.0)  # data part
        hi = M[2:].sum(axis=0)
        lo = M[:2].sum(axis=0)
        k["p_child_hi_given_parent_hi"] = float(hi[2:].sum() / hi.sum()) if hi.sum() > 0 else None
        k["p_child_hi_given_parent_lo"] = float(lo[2:].sum() / lo.sum()) if lo.sum() > 0 else None
    # queries (posterior mean + 95% CrI from Dirichlet sampling)
    queries = []
    for cfg in CONFIGS:
        sims = collections.defaultdict(list)
        for _ in range(1000):
            P = propagate(model, cfg, sample=True)
            for nd in OUTCOME_NODES:
                if P[nd] is not None:
                    sims[nd].append(summ(P[nd]))
        Pm = propagate(model, cfg)
        for nd in OUTCOME_NODES:
            if Pm[nd] is None:
                continue
            arr = np.array(sims[nd])
            dm = direct(model, nd, cfg)
            queries.append(
                dict(
                    stim=cfg[0],
                    time=cfg[1],
                    dose=cfg[2],
                    node=nd,
                    E=summ(Pm[nd])[0],
                    E_lo=float(np.percentile(arr[:, 0], 2.5)),
                    E_hi=float(np.percentile(arr[:, 0], 97.5)),
                    Pmod=summ(Pm[nd])[1],
                    P_lo=float(np.percentile(arr[:, 1], 2.5)),
                    P_hi=float(np.percentile(arr[:, 1], 97.5)),
                    E_direct=summ(dm)[0],
                    Pmod_direct=summ(dm)[1],
                    probs=Pm[nd].round(3).tolist(),
                )
            )
    res["queries"] = queries
    # marginal over all contexts (data-weighted) per node
    res["node_marginal"] = {
        nd: dict(zip(STATES, model["marg"][nd].round(3).tolist())) for nd in ORDER
    }
    # mediator evidence query: P(AHR, CELLS | allergic, preventive, mid, NFKB = large vs none)
    ev = []
    for evs, lab in ((np.array([0, 0, 0, 1.0]), "large"), (np.array([1.0, 0, 0, 0]), "none")):
        for med in ("SIRT1", "NFKB", "TH2"):
            P = propagate(model, ("allergic", "preventive", "mid"), evidence={med: evs})
            ev.append(
                dict(
                    mediator=med,
                    state=lab,
                    **{
                        nd: summ(P[nd])[0]
                        for nd in ("TH2", "CELLS", "MUCUS", "AHR", "SYMPT")
                        if nd != med
                    },
                )
            )
    res["evidence_queries"] = ev

    # ---- leave-one-study-out validation
    def loso(arms, fitkw={}):
        recs = []
        for sid in sorted({a["study"] for a in arms}):
            train = [a for a in arms if a["study"] != sid]
            test = [a for a in arms if a["study"] == sid]
            m = fit(train, **fitkw)
            for a in test:
                cfgs = ctx_weights(a)
                for nd in OUTCOME_NODES:
                    if nd not in a["nodes"]:
                        continue
                    obs = a["nodes"][nd]
                    pb = np.zeros(4)
                    pd = np.zeros(4)
                    pe = np.zeros(4)
                    pn = np.zeros(4)
                    # upstream evidence available in the held-out arm (observed parents)
                    evid = {p: a["nodes"][p] for p in PARENTS[nd] if p in a["nodes"]}
                    for cfg, f in cfgs.items():
                        Pb = propagate(m, cfg)
                        if Pb[nd] is None:
                            Pb[nd] = m["marg"][nd]
                        pb += f * Pb[nd]
                        pd += f * direct(m, nd, cfg)
                        Pn = propagate(m, cfg, leak=False)
                        pn += f * (Pn[nd] if Pn[nd] is not None else m["marg"][nd])
                        Pe = propagate(m, cfg, evidence=evid) if evid else Pb
                        pe += f * (Pe[nd] if Pe[nd] is not None else m["marg"][nd])
                    pm = m["marg"][nd]
                    pu = np.full(4, 0.25)
                    ob = obs[2] + obs[3]

                    def bs(p):
                        return float(((p - obs) ** 2).sum())

                    def bb(p):
                        return float((p[2] + p[3] - ob) ** 2)

                    recs.append(
                        dict(
                            study=sid,
                            node=nd,
                            stim=a["stim"],
                            has_parent=bool(evid),
                            w=a["w"],
                            BS_bn=bs(pb),
                            BS_bn_ev=bs(pe),
                            BS_noleak=bs(pn),
                            BS_direct=bs(pd),
                            BS_marg=bs(pm),
                            BS_unif=bs(pu),
                            BB_bn=bb(pb),
                            BB_bn_ev=bb(pe),
                            BB_direct=bb(pd),
                            BB_marg=bb(pm),
                            BB_unif=bb(pu),
                            p_bn=pb[2] + pb[3],
                            p_ev=pe[2] + pe[3],
                            obs_hi=ob,
                        )
                    )
        return recs

    L = loso(arms)

    def agg(L):
        o = {"n": len(L), "n_studies": len({x["study"] for x in L})}
        for k in (
            "BS_noleak",
            "BS_bn",
            "BS_bn_ev",
            "BS_direct",
            "BS_marg",
            "BS_unif",
            "BB_bn",
            "BB_bn_ev",
            "BB_direct",
            "BB_marg",
            "BB_unif",
        ):
            o[k] = float(np.mean([x[k] for x in L]))
        o["BSS_bn_vs_unif"] = 1 - o["BS_bn"] / o["BS_unif"]
        o["BSS_bn_vs_marg"] = 1 - o["BS_bn"] / o["BS_marg"]
        o["BSS_ev_vs_marg"] = 1 - o["BS_bn_ev"] / o["BS_marg"]
        o["BSS_direct_vs_marg"] = 1 - o["BS_direct"] / o["BS_marg"]
        # bootstrap CI over studies for BS_bn - BS_unif
        st = sorted({x["study"] for x in L})
        by = collections.defaultdict(list)
        for x in L:
            by[x["study"]].append(x)
        diffs = []
        for _ in range(1000):
            samp = RNG.choice(st, len(st))
            LL = [x for s in samp for x in by[s]]
            diffs.append(np.mean([x["BS_bn"] - x["BS_unif"] for x in LL]))
        o["diff_bn_unif_ci"] = [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]
        diffs = []
        for _ in range(1000):
            samp = RNG.choice(st, len(st))
            LL = [x for s in samp for x in by[s]]
            diffs.append(np.mean([x["BS_bn_ev"] - x["BS_marg"] for x in LL]))
        o["diff_ev_marg_ci"] = [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]
        # calibration: observed proportion >=moderate by predicted quartile
        p = np.array([x["p_bn"] for x in L])
        y = np.array([x["obs_hi"] for x in L])
        bins = np.quantile(p, [0, 0.25, 0.5, 0.75, 1.0])
        cal = []
        for i in range(4):
            m_ = (p >= bins[i]) & (p <= bins[i + 1])
            if m_.sum():
                cal.append((float(p[m_].mean()), float(y[m_].mean()), int(m_.sum())))
        o["calibration"] = cal
        return o

    res["loso"] = agg(L)
    res["loso_with_parent"] = agg([x for x in L if x["has_parent"]])
    res["loso_by_node"] = {
        nd: agg([x for x in L if x["node"] == nd])
        for nd in OUTCOME_NODES
        if len({x["study"] for x in L if x["node"] == nd}) >= 3
    }
    json.dump(L, open(f"{OUT}/loso_records.json", "w"))

    # ---- sensitivity analyses (headline: allergic/preventive/mid AHR & CELLS, viral/preventive/mid VIRUS) + LOSO BS
    def headline(m):
        out = {}
        for cfg, nd in (
            (("allergic", "preventive", "mid"), "CELLS"),
            (("allergic", "preventive", "mid"), "AHR"),
            (("allergic", "therapeutic", "mid"), "AHR"),
            (("viral", "preventive", "mid"), "VIRUS"),
            (("viral", "preventive", "mid"), "CYTO"),
        ):
            out[f"{cfg[0]}|{cfg[1]}|{cfg[2]}|{nd}"] = summ(propagate(m, cfg)[nd])[0]
        return out

    sens = []

    def run_sens(name, arms_s, **kw):
        m = fit(arms_s, **kw)
        h = headline(m)
        sens.append(dict(name=name, n_arms=len(arms_s), **h))

    run_sens("Base case (kernel prior A=2, quality×√n weights)", arms)
    run_sens("Prior concentration A=0.5", arms, A_ker=0.5, A_ctx=0.5)
    run_sens("Prior concentration A=8", arms, A_ker=8, A_ctx=8)
    run_sens("Uniform (non-monotone) KER prior", arms, prior="uniform")
    run_sens("No quality weighting", build_arms(rows, use_quality=False))
    run_sens(
        "Quantitative rows only (no qualitative)",
        build_arms(rows, metric_filter={"reversal", "relative"}),
    )
    run_sens("Reversal-metric rows only", build_arms(rows, metric_filter={"reversal"}))
    run_sens("Relative-change rows only", build_arms(rows, metric_filter={"relative"}))
    rows_noadd = [r for r in rows if not r["round3_flag"].startswith("added")]
    run_sens("Excluding rows added in round 3", build_arms(rows_noadd))
    rows_nofig = [r for r in rows if r["data_source"] != "figure_estimate"]
    run_sens("Excluding figure-estimated rows", build_arms(rows_nofig))
    sensrows = [
        o
        for o in ALL
        if o["analysis_set"] in ("primary", "sensitivity") and o["level"] != "clinical"
    ]
    run_sens("Adding non-clinical sensitivity rows", build_arms(build_rows(sensrows)))
    rows_vivo = [r for r in rows if r["level"] == "in_vivo"]
    run_sens("In vivo arms only", build_arms(rows_vivo))
    res["sensitivity"] = sens
    # alternative fuzzy partition (peaks shifted)
    global PEAKS
    old = PEAKS.copy()
    PEAKS = np.array([0.0, 0.2, 0.4, 0.7])
    rows_alt = build_rows(prim)
    run_sens("Alternative fuzzy partition (0/0.2/0.4/0.7)", build_arms(rows_alt))
    PEAKS = old
    res["sensitivity"] = sens

    # ---- external validation (clinical studies, sensitivity set)
    clin = [o for o in ALL if o["analysis_set"] == "sensitivity" and o["level"] == "clinical"]
    cv = []
    for sid in sorted({o["study_id"] for o in clin}):
        R = [o for o in clin if o["study_id"] == sid]
        s = STUDIES[sid]
        ben = 0
        adv = 0
        nc = 0
        sig = 0
        for o in R:
            out = o["outcome"].lower()
            inc_good = any(k in out for k in ("sf-36",))
            good = (o["direction"] == "decrease" and not inc_good) or (
                o["direction"] == "increase" and inc_good
            )
            bad = (o["direction"] == "increase" and not inc_good) or (
                o["direction"] == "decrease" and inc_good
            )
            ben += good
            adv += bad
            nc += o["direction"] == "no_change"
            sig += good and o["significance"] == "sig"
        cv.append(
            dict(
                study=sid,
                author=s["first_author"],
                year=s["year"],
                stim=s["stimulus_category"],
                model=s["model_summary"][:160],
                age=s["age_group"],
                n=s["n_per_group"],
                rows=len(R),
                beneficial=ben,
                adverse=adv,
                no_change=nc,
                sig_beneficial=sig,
                combination=(sid != "R077"),
            )
        )
    res["clinical"] = cv
    # model prediction for the clinical setting: local route ≈ low dose, preventive
    res["clin_pred"] = {
        f"{st}|{nd}": summ(propagate(model, (st, "preventive", "low"))[nd])[0]
        for st in ("allergic", "viral")
        for nd in ("SYMPT", "CELLS", "CYTO")
    }
    res["clin_pred_P"] = {
        f"{st}|{nd}": summ(propagate(model, (st, "preventive", "low"))[nd])[1]
        for st in ("allergic", "viral")
        for nd in ("SYMPT", "CELLS", "CYTO")
    }

    # ---- gap map
    gap = {}
    for nd in ORDER:
        for st in ("allergic", "viral"):
            for lev in ("in_vitro", "in_vivo"):
                gap[f"{nd}|{st}|{lev}"] = len(
                    {
                        r["study_id"]
                        for r in net
                        if r["node"] == nd
                        and r["stimulus_category"] == st
                        and (
                            r["level"] in ("in_vitro", "ex_vivo")
                            if lev == "in_vitro"
                            else r["level"] == "in_vivo"
                        )
                    }
                )
            for t in ("preventive", "therapeutic"):
                gap[f"{nd}|{st}|{t}"] = len(
                    {
                        r["study_id"]
                        for r in net
                        if r["node"] == nd and r["stimulus_category"] == st and r["time_ctx"] == t
                    }
                )
    res["gap"] = gap
    res["juvenile_arms"] = len(
        {a["study"] for a in arms if STUDIES[a["study"]]["age_group"] == "juvenile"}
    )

    # save rows-level derived table
    with open(f"{OUT}/rows_derived.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "row_id",
                "study_id",
                "level",
                "stimulus_category",
                "outcome_domain",
                "outcome",
                "node",
                "orientation",
                "metric",
                "benefit_x",
                "mu_none",
                "mu_small",
                "mu_moderate",
                "mu_large",
                "dose_std",
                "dose_kind",
                "hed_adult_mgkg",
                "hed_child_mgkg",
                "dose_band",
                "timing_ctx",
                "route_ctx",
            ]
        )
        for r in rows:
            m = r["mem"] if r["mem"] is not None else [None] * 4
            w.writerow(
                [
                    r["row_id"],
                    r["study_id"],
                    r["level"],
                    r["stimulus_category"],
                    r["outcome_domain"],
                    r["outcome"],
                    r["node"],
                    r["orient"],
                    r["metric"],
                    None if r["x"] is None else round(r["x"], 4),
                    *[None if v is None else round(float(v), 3) for v in m],
                    r["dose_std"],
                    r["dose_kind"],
                    None if r["hed_adult"] is None else round(r["hed_adult"], 3),
                    None if r["hed_child"] is None else round(r["hed_child"], 3),
                    dose_band(r),
                    r["time_ctx"],
                    r["route_ctx"],
                ]
            )
    json.dump(res, open(f"{OUT}/results.json", "w"), indent=1, default=float)
    print(
        json.dumps(
            {
                k: v
                for k, v in res.items()
                if k
                not in (
                    "queries",
                    "meta",
                    "ker",
                    "gap",
                    "nodes",
                    "stim_detail",
                    "loso_by_node",
                    "clinical",
                )
            },
            indent=1,
            default=float,
        )
    )


if __name__ == "__main__":
    main()
