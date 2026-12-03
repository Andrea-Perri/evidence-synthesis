"""
Air pollution and cardiovascular / respiratory morbidity in Europe: full meta-analytic synthesis.

Methods: REML + Hartung-Knapp-Sidik-Jonkman random effects, broad and fine (sub-outcome) pools,
three-level model (estimates nested in source cohorts), univariable and AIC-ranked multivariable
meta-regression with permutation p-values, Egger, trim-and-fill, PET/PEESE, E-value, BIC-based
robust Bayesian model averaging, limit meta-analysis, Doi/LFK, Galbraith, Baujat,
decision curve for PM2.5 targets, risk-of-bias sensitivity.
Every estimator is written out here (numpy only) so the results do not depend on a package version.

Broad pools: each study contributes a single point. If a study reports an overall
('total') estimate for the pollutant x category (IsTotal==1) only that estimate is
used for the broad pool (avoids double-counting overlapping sub-outcomes); otherwise
all its rows are inverse-variance combined (identical to the previous analysis, where
every row had IsTotal==0).
"""

import csv
import math
import random
import warnings
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update(
    {
        "font.size": 11,
        "axes.titlesize": 12,
        "axes.labelsize": 11,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "legend.fontsize": 9,
        "savefig.dpi": 200,
    }
)

warnings.filterwarnings("ignore")
np.random.seed(42)
random.seed(42)

HERE = Path(__file__).resolve().parent
IN = HERE / "data" / "effects_curated_v7.csv"  # built by build_dataset_v7.py
WS = HERE / "output"  # result tables
FIG = WS / "figures"
FIG.mkdir(exist_ok=True, parents=True)
# Common exposure increment per pollutant (ug/m3); every estimate is rescaled to it
TARGET = {
    "PM2.5": 10.0,
    "PM10": 10.0,
    "PM_coarse": 10.0,
    "NO2": 10.0,
    "NOx": 10.0,
    "O3": 10.0,
    "SO2": 10.0,
    "BC": 1.0,
}
TCR = {
    1: 12.706,
    2: 4.303,
    3: 3.182,
    4: 2.776,
    5: 2.571,
    6: 2.447,
    7: 2.365,
    8: 2.306,
    9: 2.262,
    10: 2.228,
    11: 2.201,
    12: 2.179,
    13: 2.160,
    14: 2.145,
    15: 2.131,
    16: 2.120,
    17: 2.110,
    18: 2.101,
    19: 2.093,
    20: 2.086,
    21: 2.080,
    22: 2.074,
    23: 2.069,
    24: 2.064,
    25: 2.060,
    26: 2.056,
    27: 2.052,
    28: 2.048,
    29: 2.045,
}


# Two-sided 97.5% t quantiles, so the script needs no scipy
def tcrit(df):
    return 1.959964 if df >= 30 else TCR.get(df, 1.96)


# ---------- distributions ----------
def Phi(z):
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def chi2_p(Q, df):
    """Upper-tail chi-square p-value, Wilson-Hilferty approximation."""
    if df <= 0:
        return 1.0
    h = 2.0 / (9.0 * df)
    z = ((Q / df) ** (1 / 3) - (1 - h)) / math.sqrt(h)
    return 1 - Phi(z)


def t_p_two(t, df):
    if df < 1:
        return 1.0
    t = abs(t)
    if df >= 30:
        return 2 * (1 - Phi(t))
    xs = np.linspace(t, t + 50, 2000)
    lc = math.lgamma((df + 1) / 2) - math.lgamma(df / 2) - 0.5 * math.log(df * math.pi)
    trapz = getattr(np, "trapezoid", None) or np.trapz  # renamed in NumPy 2
    pdf = np.exp(lc - ((df + 1) / 2) * np.log(1 + xs * xs / df))
    return min(1.0, 2 * trapz(pdf, xs))


# ---------- harmonisation ----------
def harmonise(r):
    """log-RR and SE per TARGET increment; assumes a log-linear exposure-response."""
    val, lo, hi, incr = r["Value"], r["CI_low"], r["CI_high"], r["Increment"]
    lnRR = math.log(val)
    se = (math.log(hi) - math.log(lo)) / (2 * 1.959964)
    tgt = TARGET.get(r["Pollutant"], 10.0)
    scale = tgt / incr
    return pd.Series(
        {
            "lnRR": lnRR * scale,
            "SE": abs(se * scale),
            "var": (se * scale) ** 2,
            "scale": scale,
            "RR_h": math.exp(lnRR * scale),
        }
    )


# ---------- REML / RE-HKSJ ----------
def reml_tau2(y, v, mx=600, tol=1e-10):
    y = np.asarray(y)
    v = np.asarray(v)
    k = len(y)
    if k < 2:
        return 0.0
    w = 1 / v
    wb = w.sum()
    yb = (w * y).sum() / wb
    Q = (w * (y - yb) ** 2).sum()
    c = wb - (w**2).sum() / wb
    t2 = max(0.0, (Q - (k - 1)) / c) if c > 0 else 0.0
    for _ in range(mx):
        ws = 1 / (v + t2)
        ws_s = ws.sum()
        yb2 = (ws * y).sum() / ws_s
        nt = ((ws**2 * ((y - yb2) ** 2 - v)).sum() + 1 / ws_s) / (ws**2).sum()
        nt = max(0.0, nt)
        if abs(nt - t2) < tol:
            t2 = nt
            break
        t2 = nt
    return t2


def reml_logL(y, v, X, t2):
    y = np.asarray(y)
    v = np.asarray(v)
    X = np.asarray(X)
    k, p = X.shape
    W = np.diag(1 / (v + t2))
    XtWX = X.T @ W @ X
    try:
        inv = np.linalg.inv(XtWX)
    except:
        return -np.inf
    b = inv @ X.T @ W @ y
    res = y - X @ b
    s1, ld1 = np.linalg.slogdet(W)
    s2, ld2 = np.linalg.slogdet(XtWX)
    if s1 <= 0 or s2 <= 0:
        return -np.inf
    return 0.5 * ld1 - 0.5 * ld2 - 0.5 * (res @ W @ res) - 0.5 * (k - p) * math.log(2 * math.pi)


def re_hksj(y, v):
    """Random-effects pool; the HKSJ SE is never allowed below the standard SE (conservative variant)."""
    y = np.asarray(y)
    v = np.asarray(v)
    k = len(y)
    t2 = reml_tau2(y, v)
    ws = 1 / (v + t2)
    ws_s = ws.sum()
    pooled = (ws * y).sum() / ws_s
    se = 1 / math.sqrt(ws_s)
    wfe = 1 / v
    yb = (wfe * y).sum() / wfe.sum()
    Q = (wfe * (y - yb) ** 2).sum()
    dfQ = k - 1
    I2 = max(0.0, (Q - dfQ) / Q) * 100 if Q > 0 else 0.0
    if k > 1:
        q = (ws * (y - pooled) ** 2).sum() / (k - 1)
        se_h = max(math.sqrt(max(q, 1e-12) / ws_s), se)
    else:
        se_h = se
    tc = tcrit(k - 1)
    pi = math.sqrt(t2 + se_h**2)
    return dict(
        k=k,
        tau2=t2,
        pooled=pooled,
        se=se,
        se_hksj=se_h,
        tcrit=tc,
        Q=Q,
        p_Q=chi2_p(Q, dfQ),
        I2=I2,
        ci_low=pooled - tc * se_h,
        ci_high=pooled + tc * se_h,
        pi_low=pooled - tc * pi,
        pi_high=pooled + tc * pi,
    )


def egger(y, se):
    if len(y) < 3 or np.std(1 / se) == 0:
        return None
    z = y / se
    prec = 1 / se
    slope, intc = np.polyfit(prec, z, 1)
    res = z - (slope * prec + intc)
    s2 = (res**2).sum() / (len(y) - 2)
    xm = prec.mean()
    xs = ((prec - xm) ** 2).sum()
    se_i = math.sqrt(s2 * (1 / len(y) + xm**2 / xs))
    return 2 * (1 - Phi(abs(intc / se_i)))


# ---------- aggregation with IsTotal broad rule ----------
AGG_COLS = [
    "Year",
    "Country",
    "Design",
    "Term",
    "ExposureModel",
    "SourceCohort",
    "Sample_size_num",
    "Outcome_type_class",
    "ExposureModel_class",
    "Country_group",
    "PM25_mean_study",
    "PM10_mean_study",
    "NO2_mean_study",
    "NOx_mean_study",
    "O3_mean_study",
    "Followup_years",
    "Outcome_subtype",
]


def study_agg(g):
    if len(g) == 1:
        r = g.iloc[0]
        out = {c: r.get(c, np.nan) for c in ["lnRR", "SE", "var"] + AGG_COLS}
        return pd.Series(out)
    w = 1 / g["var"]
    out = {
        "lnRR": (w * g["lnRR"]).sum() / w.sum(),
        "SE": 1 / math.sqrt(w.sum()),
        "var": 1 / w.sum(),
    }
    for c in AGG_COLS:
        out[c] = g[c].iloc[0]
    return pd.Series(out)


def broad_rows(grp):
    """Per article: keep only IsTotal==1 rows if present, else all rows."""
    parts = []
    for _, g in grp.groupby("ArticleKey"):
        parts.append(g[g["IsTotal"] == 1] if (g["IsTotal"] == 1).any() else g)
    return pd.concat(parts)


def aggregate(grp, broad=True):
    g = broad_rows(grp) if broad else grp
    return g.groupby("ArticleKey").apply(study_agg, include_groups=False).reset_index()


# ---------- meta-regression ----------
def metareg(y, v, X, mx=80, tol=1e-9):
    y = np.asarray(y, float)
    v = np.asarray(v, float)
    X = np.asarray(X, float)
    k, p = X.shape
    if k <= p:
        return None
    t2 = reml_tau2(y, v)
    for _ in range(mx):
        W = np.diag(1 / (v + t2))
        XtW = X.T @ W
        XtWX = XtW @ X
        try:
            cov = np.linalg.inv(XtWX)
            b = cov @ XtW @ y
        except:
            return None
        res = y - X @ b
        H = X @ cov @ XtW
        tr = np.trace(W) - np.trace(W @ H)
        tr = tr if tr > 0 else 1
        nt = max(0.0, (res @ W @ res - (k - p)) / tr)
        if abs(nt - t2) < tol:
            t2 = nt
            break
        t2 = nt
    ws = 1 / (v + t2)
    q = (ws * res**2).sum() / (k - p) if k > p else 1.0
    cov_h = cov * max(q, 1.0)
    se_h = np.sqrt(np.diag(cov_h))
    df = k - p
    p_h = np.array([t_p_two(bb / ss, df) if ss > 0 else 1.0 for bb, ss in zip(b, se_h)])
    lL = reml_logL(y, v, X, t2)
    return dict(
        beta=b,
        se_b_hksj=se_h,
        p_hksj=p_h,
        tau2=t2,
        k=k,
        p=p,
        df=df,
        AIC=(-2 * lL + 2 * p if math.isfinite(lL) else np.inf),
        resid=res,
    )


# ---------- three-level ----------
def three_level(agg, group="SourceCohort", mx=200, tol=1e-9):
    """Estimates nested in source cohorts (e.g. ESCAPE, ELAPSE): splits tau2 into between/within."""
    y = agg["lnRR"].values
    v = agg["var"].values
    grp = agg[group].values
    k = len(y)
    groups = list(pd.unique(grp))
    G = len(groups)
    tt = reml_tau2(y, v)
    tb = tt / 2
    tw = tt / 2
    for _ in range(mx):
        bh = {}
        wo = {}
        for g in groups:
            m = grp == g
            w = 1 / (v[m] + tw)
            bh[g] = (w * y[m]).sum() / w.sum()
            wo[g] = w.sum()
        vg = np.array([1 / wo[g] for g in groups])
        bg = np.array([bh[g] for g in groups])
        wg = 1 / (vg + tb)
        mu = (wg * bg).sum() / wg.sum()
        Qb = (wg * (bg - mu) ** 2).sum()
        ntb = (
            max(0.0, (Qb - (G - 1)) / (wg.sum() - (wg**2).sum() / wg.sum()))
            if G > 1 and (wg.sum() - (wg**2).sum() / wg.sum()) > 0
            else 0.0
        )
        ess = 0.0
        den = 0.0
        for g in groups:
            m = grp == g
            n = m.sum()
            if n < 2:
                continue
            w = 1 / (v[m] + tw)
            yi = y[m]
            mg = (w * yi).sum() / w.sum()
            ess += (w * (yi - mg) ** 2).sum()
            den += n - 1
        ntw = (
            (
                max(0.0, tw + 0.5 * (ess / den - 1) * tw)
                if tw > 0
                else max(0.0, ess / den - np.mean(v))
            )
            if den > 0
            else tw
        )
        if abs(ntb - tb) < tol and abs(ntw - tw) < tol:
            tb, tw = ntb, ntw
            break
        tb, tw = ntb, ntw
    weff = 1 / (v + tw + tb)
    mu = (weff * y).sum() / weff.sum()
    se = 1 / math.sqrt(weff.sum())
    return dict(
        k=k,
        G=G,
        mu=mu,
        se=se,
        tau_b2=tb,
        tau_w2=tw,
        tau2_total=tb + tw,
        ci_low=mu - 1.96 * se,
        ci_high=mu + 1.96 * se,
        pct_between=100 * tb / (tb + tw) if (tb + tw) > 0 else 0.0,
    )


def permutation_p(y, v, mod, nperm=1000):
    y = np.asarray(y)
    v = np.asarray(v)
    mod = np.asarray(mod)
    k = len(y)
    t2 = reml_tau2(y, v)
    X = np.column_stack([np.ones(k), mod])
    W = np.diag(1 / (v + t2))
    try:
        b = np.linalg.solve(X.T @ W @ X, X.T @ W @ y)
    except:
        return None
    b1 = b[1]
    c = 0
    for _ in range(nperm):
        mp = mod[np.random.permutation(k)]
        Xp = np.column_stack([np.ones(k), mp])
        try:
            bp = np.linalg.solve(Xp.T @ W @ Xp, Xp.T @ W @ y)
            if abs(bp[1]) >= abs(b1):
                c += 1
        except:
            pass
    return (c + 1) / (nperm + 1)


# ---------- publication bias ----------
def trim_fill(y, v):
    y = np.asarray(y, float)
    v = np.asarray(v, float)
    if len(y) < 3:
        return None
    pooled = re_hksj(y, v)["pooled"]
    yc = y.copy()
    vc = v.copy()
    pc = pooled
    L0 = 0
    for _ in range(30):
        rs = (np.argsort(np.argsort(np.abs(yc - pc))) + 1) * np.sign(yc - pc)
        Tn = rs[rs > 0].sum()
        kc = len(yc)
        Ln = max(0, int(round((4 * Tn - kc * (kc + 1)) / (2 * kc - 1))))
        if Ln == 0:
            break
        keep = np.argsort(yc)[::-1][Ln:]
        yc = yc[keep]
        vc = vc[keep]
        nn = re_hksj(yc, vc)
        if abs(nn["pooled"] - pc) < 1e-6:
            L0 = Ln
            break
        pc = nn["pooled"]
        L0 = Ln
    yi = 2 * pc - np.sort(y)[::-1][:L0]
    vi = np.sort(v)[::-1][:L0]
    rf = re_hksj(np.concatenate([y, yi]), np.concatenate([v, vi]))
    return dict(
        L0=L0,
        pooled_orig=pooled,
        pooled_adj=rf["pooled"],
        ci_low_adj=rf["ci_low"],
        ci_high_adj=rf["ci_high"],
        y_imputed=yi,
        v_imputed=vi,
    )


def pet_peese(y, se):
    y = np.asarray(y)
    se = np.asarray(se)
    k = len(y)
    w = 1 / se**2
    W = np.diag(w)
    out = {}
    for nm, xx in [("PET", se), ("PEESE", se**2)]:
        X = np.column_stack([np.ones(k), xx])
        try:
            b = np.linalg.solve(X.T @ W @ X, X.T @ W @ y)
            cov = np.linalg.inv(X.T @ W @ X)
            s = np.sqrt(np.diag(cov))
            out[nm + "_RR"] = math.exp(b[0])
            out[nm + "_p"] = 2 * (1 - Phi(abs(b[0] / s[0])))
        except:
            out[nm + "_RR"] = None
            out[nm + "_p"] = None
    return out


def evalue(rr, lo, hi):
    def E(x):
        if x < 1:
            x = 1 / x
        return x + math.sqrt(x * (x - 1))

    e = E(rr)
    if lo > 1:
        ec = E(lo)
    elif hi < 1:
        ec = E(hi)
    else:
        ec = 1.0
    return e, ec


def robma_bic(y, v):
    """Simplified robust Bayesian model averaging over {effect±}x{het±} via BIC marginal likelihoods."""
    y = np.asarray(y)
    v = np.asarray(v)
    k = len(y)
    # four models: no effect/no heterogeneity (00), effect only (10), heterogeneity only (01), both (11)
    t2 = reml_tau2(y, v)
    ws = 1 / (v + t2)
    mu = (ws * y).sum() / ws.sum()

    def ll(mu_, t2_):
        s = v + t2_
        return -0.5 * (np.log(2 * math.pi * s) + (y - mu_) ** 2 / s).sum()

    L00 = ll(0.0, 0.0)
    L10 = ll((1 / v * y).sum() / (1 / v).sum(), 0.0)
    L01 = ll(0.0, reml_tau2(y, v))
    L11 = ll(mu, t2)
    BIC = {
        "00": -2 * L00 + 0 * math.log(k),
        "10": -2 * L10 + 1 * math.log(k),
        "01": -2 * L01 + 1 * math.log(k),
        "11": -2 * L11 + 2 * math.log(k),
    }
    m = min(BIC.values())
    post = {kk: math.exp(-0.5 * (BIC[kk] - m)) for kk in BIC}
    s = sum(post.values())
    post = {kk: post[kk] / s for kk in post}
    pH1 = post["10"] + post["11"]  # effect present
    pHet = post["01"] + post["11"]
    BFeff = pH1 / (1 - pH1) if pH1 < 1 else 1e12
    BFhet = pHet / (1 - pHet) if pHet < 1 else 1e12
    rr_avg = math.exp(mu * pH1)  # model-averaged (shrink toward null by P(H0))
    return dict(BF_effect=BFeff, BF_het=BFhet, Prob_H1=pH1, RR_averaged=rr_avg)


def limit_meta(y, v):
    """Rücker limit meta-analysis: shrunken effects regressed on SE within RE framework."""
    y = np.asarray(y)
    v = np.asarray(v)
    k = len(y)
    t2 = reml_tau2(y, v)
    se = np.sqrt(v)
    re = re_hksj(y, v)
    w = 1 / (v + t2)
    W = np.diag(w)
    X = np.column_stack([np.ones(k), se])
    try:
        b = np.linalg.solve(X.T @ W @ X, X.T @ W @ y)
        cov = np.linalg.inv(X.T @ W @ X)
        sb = np.sqrt(np.diag(cov))
    except:
        return None
    mu0 = b[0]
    se0 = sb[0]
    return dict(
        RR_RE=math.exp(re["pooled"]),
        RR_RE_lo=math.exp(re["ci_low"]),
        RR_RE_hi=math.exp(re["ci_high"]),
        RR_limit=math.exp(mu0),
        RR_limit_lo=math.exp(mu0 - 1.96 * se0),
        RR_limit_hi=math.exp(mu0 + 1.96 * se0),
        slope=b[1],
        slope_se=sb[1],
    )


def doi_lfk(y, se):
    z = np.sort(y / se)
    k = len(z)
    mean = z.mean()
    med = np.median(z)
    sem = z.std(ddof=1) / math.sqrt(k)
    return (mean - med) / sem if sem > 0 else 0.0


def galbraith_out(y, se, pooled):
    z = y / se
    prec = 1 / se
    resid = z - pooled * prec
    idx = np.abs(resid) > 2
    return idx


def decision_curve(lnrr_per_ug, se_per_ug, baseline=13.9, targets=None):
    """Expected relative risk reduction if PM2.5 fell from the baseline mean (ug/m3) to each target."""
    if targets is None:
        targets = np.arange(2.0, 20.6, 0.5)
    rows = []
    for tg in targets:
        d = baseline - tg
        rrr = 1 - math.exp(-lnrr_per_ug * d)
        lo = 1 - math.exp(-(lnrr_per_ug - 1.96 * se_per_ug) * d)
        hi = 1 - math.exp(-(lnrr_per_ug + 1.96 * se_per_ug) * d)
        rows.append(
            dict(
                Target_PM25=tg,
                Expected_RRR_pct=rrr * 100,
                CI_low_pct=min(lo, hi) * 100,
                CI_high_pct=max(lo, hi) * 100,
            )
        )
    return pd.DataFrame(rows)


# ---------- figures ----------
def forest(agg, name, res, fn, lab="ArticleKey"):
    import matplotlib.ticker as _mt

    agg = agg.copy().sort_values("lnRR")
    n = len(agg)
    RR = np.exp(agg["lnRR"])
    LL = np.exp(agg["lnRR"] - 1.96 * agg["SE"])
    UL = np.exp(agg["lnRR"] + 1.96 * agg["SE"])
    yy = np.arange(n, 0, -1)
    fig, ax = plt.subplots(figsize=(11, max(3.6, 0.52 * n + 2.2)))
    ax.errorbar(
        RR,
        yy,
        xerr=[RR - LL, UL - RR],
        fmt="s",
        color="#1f4e79",
        ecolor="#8a8a8a",
        capsize=3,
        markersize=6,
        lw=1.4,
        zorder=3,
    )
    pRR = math.exp(res["pooled"])
    pLO = math.exp(res["ci_low"])
    pHI = math.exp(res["ci_high"])
    ax.plot(
        [math.exp(res["pi_low"]), math.exp(res["pi_high"])],
        [0, 0],
        color="#c00000",
        alpha=0.35,
        lw=4,
        zorder=2,
        label="95% prediction interval",
    )
    ax.errorbar(
        [pRR],
        [0],
        xerr=[[pRR - pLO], [pHI - pRR]],
        fmt="D",
        color="#c00000",
        capsize=5,
        markersize=12,
        lw=1.8,
        zorder=4,
        label="Pooled estimate (RE, HKSJ)",
    )
    ax.axvline(1, ls="--", c="#444444", lw=1, zorder=1)
    ax.set_yticks(list(yy) + [0])
    ax.set_yticklabels([str(l) for l in agg[lab]] + ["Pooled"], fontsize=10)
    ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.set_ylim(-1.4, n + 1.4)
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(_mt.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlabel(
        "Relative risk per 10 ug/m3".replace("ug/m3", "µg/m³")
        + (" (black carbon: per 1 µg/m³)" if "BC" in name else "")
    )
    ax.set_xlim(min(0.6, LL.min() * 0.85), max(1.6, UL.max() * 1.15))
    tr = ax.get_yaxis_transform()
    ax.text(
        1.02,
        n + 0.9,
        "RR (95% CI)",
        transform=tr,
        va="center",
        ha="left",
        fontsize=9,
        fontweight="bold",
        clip_on=False,
    )
    for yi, r, l, u in zip(yy, RR, LL, UL):
        ax.text(
            1.02,
            yi,
            f"{r:.2f} ({l:.2f}–{u:.2f})",
            transform=tr,
            va="center",
            ha="left",
            fontsize=9,
            clip_on=False,
        )
    ax.text(
        1.02,
        0,
        f"{pRR:.2f} ({pLO:.2f}–{pHI:.2f})",
        transform=tr,
        va="center",
        ha="left",
        fontsize=9,
        fontweight="bold",
        clip_on=False,
    )
    ax.set_title(
        f"{name.replace(chr(95),chr(32)+chr(8211)+chr(32))}: pooled RR {pRR:.2f} (95% CI {pLO:.2f}–{pHI:.2f}); k = {res['k']}; I² = {res['I2']:.0f}%",
        fontsize=12.5,
        fontweight="bold",
        pad=12,
    )
    ax.grid(axis="x", ls=":", alpha=0.4)
    ax.legend(loc="lower right", fontsize=9, framealpha=0.92)
    plt.tight_layout()
    plt.savefig(fn, dpi=200, bbox_inches="tight")
    plt.close()


def funnel(agg, name, res, fn):
    import matplotlib.ticker as _mt

    y = agg["lnRR"].values
    se = agg["SE"].values
    fig, ax = plt.subplots(figsize=(7.5, 5.8))
    pooled = res["pooled"]
    semax = max(se) * 1.1 if len(se) else 0.1
    ys = np.linspace(0, semax, 100)
    ax.plot(np.exp(pooled - 1.96 * ys), ys, ls="--", c="#8a8a8a", lw=1.1, zorder=1)
    ax.plot(
        np.exp(pooled + 1.96 * ys),
        ys,
        ls="--",
        c="#8a8a8a",
        lw=1.1,
        zorder=1,
        label="95% pseudo-confidence region",
    )
    ax.scatter(np.exp(y), se, color="#1f4e79", s=60, edgecolor="white", linewidth=0.8, zorder=3)
    ax.axvline(math.exp(pooled), ls="-", c="#c00000", lw=1.6, zorder=2, label="Pooled RR")
    ax.axvline(1, ls=":", c="#444444", lw=1, zorder=1)
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(_mt.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlabel("Relative risk per 10 µg/m³")
    ax.set_ylabel("Standard error")
    ax.set_title(
        f"Funnel plot: {name.replace(chr(95),chr(32)+chr(8211)+chr(32))}",
        fontsize=12.5,
        fontweight="bold",
    )
    ax.legend(fontsize=9, framealpha=0.92)
    plt.tight_layout()
    plt.savefig(fn, dpi=200, bbox_inches="tight")
    plt.close()


def bubble(agg, name, col, fn, xlabel):
    fig, ax = plt.subplots(figsize=(7, 5))
    y = agg["lnRR"].values
    se = agg["SE"].values
    x = agg[col].values.astype(float)
    m = ~np.isnan(x)
    if m.sum() < 4:
        plt.close()
        return False
    x, y, se = x[m], y[m], se[m]
    s = 1 / (se**2 + 1e-6)
    s = 30 + 200 * (s - s.min()) / (s.max() - s.min() + 1e-9)
    ax.scatter(x, np.exp(y), s=s, c="#0b6e9c", alpha=0.6, edgecolor="black", lw=0.5)
    w = 1 / se**2
    A = np.vstack([np.ones_like(x), x]).T
    try:
        b = np.linalg.solve(A.T @ np.diag(w) @ A, A.T @ (w * y))
        xs = np.linspace(x.min(), x.max(), 50)
        ax.plot(xs, np.exp(b[0] + b[1] * xs), "r--", lw=1.5)
    except:
        pass
    ax.axhline(1, c="black", ls="--", alpha=0.5, lw=0.7)
    ax.set_yscale("log")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("RR per 10 µg/m³")
    ax.set_title(f"Bubble: {name} ~ {xlabel}", fontsize=10)
    plt.tight_layout()
    plt.savefig(fn, dpi=140, bbox_inches="tight")
    plt.close()
    return True


def doi_plot(y, se, name, fn):
    z = np.sort(y / se)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.fill_between(range(len(z)), z, np.median(z), alpha=0.3, color="#0b6e9c")
    ax.plot(range(len(z)), z, "o-", color="#0b6e9c")
    ax.axhline(np.median(z), ls="--", c="red")
    ax.set_title(f"Doi plot: {name} (LFK={doi_lfk(y,se):.2f})", fontsize=10)
    ax.set_xlabel("rank")
    ax.set_ylabel("Z = lnRR/SE")
    plt.tight_layout()
    plt.savefig(fn, dpi=140, bbox_inches="tight")
    plt.close()


def galbraith_plot(y, se, pooled, name, fn):
    z = y / se
    prec = 1 / se
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(prec, z, color="#0b6e9c", s=40)
    xs = np.linspace(0, prec.max() * 1.05, 50)
    for off, st in [(0, "-"), (2, "--"), (-2, "--")]:
        ax.plot(xs, pooled * xs + off, st, c="red", alpha=0.5, lw=1)
    ax.set_xlabel("precision 1/SE")
    ax.set_ylabel("Z = lnRR/SE")
    ax.set_title(f"Galbraith: {name}", fontsize=10)
    plt.tight_layout()
    plt.savefig(fn, dpi=140, bbox_inches="tight")
    plt.close()


def baujat_plot(agg, name, fn):
    y = agg["lnRR"].values
    v = agg["var"].values
    k = len(y)
    res = re_hksj(y, v)
    wfe = 1 / v
    yb = (wfe * y).sum() / wfe.sum()
    Qc = wfe * (y - yb) ** 2
    infl = []
    for i in range(k):
        m = np.ones(k, bool)
        m[i] = False
        ri = re_hksj(y[m], v[m])
        infl.append((res["pooled"] - ri["pooled"]) ** 2 / (res["se"] ** 2 + 1e-12))
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(Qc, infl, color="#0b6e9c", s=40)
    for i, l in enumerate(agg["ArticleKey"]):
        if Qc[i] > np.percentile(Qc, 70) or infl[i] > np.percentile(infl, 70):
            ax.text(Qc[i], infl[i], str(l), fontsize=7)
    ax.set_xlabel("Contribution to heterogeneity (Q)")
    ax.set_ylabel("Influence on pooled")
    ax.set_title(f"Baujat: {name}", fontsize=10)
    plt.tight_layout()
    plt.savefig(fn, dpi=140, bbox_inches="tight")
    plt.close()


# ===================================================================== MAIN
def ak(r):  # article key, e.g. "Stafoggia_2022"
    return f"{str(r['Author']).split(',')[0].split(' ')[0]}_{int(r['Year'])}"


def main():
    df = pd.read_csv(IN)
    df = pd.concat([df, df.apply(harmonise, axis=1)], axis=1)
    # estimates that would need more than 5x rescaling (e.g. per 1 ug/m3 -> per 10) are dropped
    df["ExtrapolatedHeavily"] = df["scale"].abs() > 5
    df["ArticleKey"] = df.apply(ak, axis=1)
    dm = df[~df["ExtrapolatedHeavily"]].copy()
    print(
        f"v7 effects {len(df)} -> after extrapolation filter {len(dm)} | studies={dm['ArticleKey'].nunique()}"
    )

    MAIN8 = [
        ("PM2.5", "CVD"),
        ("PM2.5", "Respiratory"),
        ("PM10", "CVD"),
        ("PM10", "Respiratory"),
        ("NO2", "CVD"),
        ("NO2", "Respiratory"),
        ("NOx", "CVD"),
        ("O3", "Respiratory"),
    ]
    pools = []
    uni = []
    multi = []
    three = []
    tf = []
    evals = []
    rob = []
    lim = []
    dois = []
    galb = []
    sens = []

    # ---- broad pools: one point per study (IsTotal rule, see aggregate()) ----
    for (poll, oc), grp in dm.groupby(["Pollutant", "OutcomeCategory"]):
        agg = aggregate(grp, broad=True)
        k = len(agg)
        name = f"{poll}_{oc}"
        if k < 3:
            pools.append(
                dict(
                    Stratum="Broad",
                    Pollutant=poll,
                    OutcomeCategory=oc,
                    Outcome_subtype="",
                    k=k,
                    skipped=True,
                )
            )
            continue
        y = agg["lnRR"].values
        v = agg["var"].values
        se = agg["SE"].values
        res = re_hksj(y, v)
        pe = egger(y, se)
        pools.append(
            dict(
                Stratum="Broad",
                Pollutant=poll,
                OutcomeCategory=oc,
                Outcome_subtype="",
                k=k,
                RR=math.exp(res["pooled"]),
                RR_low=math.exp(res["ci_low"]),
                RR_high=math.exp(res["ci_high"]),
                tau2=res["tau2"],
                I2=res["I2"],
                Q=res["Q"],
                p_Q=res["p_Q"],
                PI_low=math.exp(res["pi_low"]),
                PI_high=math.exp(res["pi_high"]),
                p_egger=pe,
            )
        )
        forest(agg, name, res, FIG / f"forest_broad_{name.replace('/','_')}.png")
        funnel(agg, name, res, FIG / f"funnel_{name.replace('/','_')}.png")
        # E-value, RoBMA, limit, Doi, Galbraith for the 8 main pools
        if (poll, oc) in MAIN8 or k >= 4:
            e, ec = evalue(
                math.exp(res["pooled"]), math.exp(res["ci_low"]), math.exp(res["ci_high"])
            )
            evals.append(
                dict(
                    Pool=name,
                    k=k,
                    RR=math.exp(res["pooled"]),
                    CI_low=math.exp(res["ci_low"]),
                    CI_high=math.exp(res["ci_high"]),
                    E_estimate=e,
                    E_CI=ec,
                )
            )
            rb = robma_bic(y, v)
            rob.append(dict(Pool=name, k=k, **{kk: round(rb[kk], 4) for kk in rb}))
            lm = limit_meta(y, v)
            if lm:
                lim.append(dict(Pool=name, k=k, **{kk: lm[kk] for kk in lm}))
            dois.append(dict(Pool=name, k=k, LFK=doi_lfk(y, se)))
            doi_plot(y, se, name, FIG / f"doi_{name.replace('/','_')}.png")
            out = galbraith_out(y, se, res["pooled"])
            galb.append(
                dict(
                    Pool=name,
                    k=k,
                    n_outliers=int(out.sum()),
                    outlier_studies="; ".join(sorted(agg["ArticleKey"][out])),
                )
            )
            galbraith_plot(
                y, se, res["pooled"], name, FIG / f"galbraith_{name.replace('/','_')}.png"
            )
        # three-level
        if k >= 4 and agg["SourceCohort"].nunique() >= 2:
            r3 = three_level(agg)
            three.append(
                dict(
                    Pollutant=poll,
                    OutcomeCategory=oc,
                    k=k,
                    G_sources=r3["G"],
                    RR_2level=math.exp(res["pooled"]),
                    RR_3level=math.exp(r3["mu"]),
                    CI_3level=f"{math.exp(r3['ci_low']):.3f}-{math.exp(r3['ci_high']):.3f}",
                    tau2_2L=res["tau2"],
                    tau2_3L=r3["tau2_total"],
                    tau_b2=r3["tau_b2"],
                    tau_w2=r3["tau_w2"],
                    pct_between=r3["pct_between"],
                )
            )
        # meta-regression k>=6
        if k < 6:
            continue
        agg["Year_c"] = agg["Year"].astype(float) - agg["Year"].astype(float).mean()
        agg["Long_term"] = (agg["Term"].astype(str) == "Long").astype(int)
        agg["UK"] = agg["Country"].astype(str).str.contains("UK", case=False, na=False).astype(int)
        agg["Italy"] = (
            agg["Country"].astype(str).str.contains("Italy", case=False, na=False).astype(int)
        )
        agg["Poland"] = (
            agg["Country"].astype(str).str.contains("Poland", case=False, na=False).astype(int)
        )
        agg["Nordic"] = (
            agg["Country"]
            .astype(str)
            .str.contains(
                "Denmark|Sweden|Norway|Iceland|Northern", regex=True, case=False, na=False
            )
            .astype(int)
        )
        agg["Hosp"] = (agg["Outcome_type_class"].astype(str) == "Hospitalisation/ED").astype(int)
        agg["Incid"] = (agg["Outcome_type_class"].astype(str) == "Incidence").astype(int)
        agg["logN"] = np.log1p(
            agg["Sample_size_num"]
            .astype(float)
            .fillna(agg["Sample_size_num"].astype(float).median())
        )
        agg["logN_c"] = agg["logN"] - agg["logN"].mean()
        cmean = {
            "PM2.5": "PM25_mean_study",
            "PM10": "PM10_mean_study",
            "NO2": "NO2_mean_study",
            "NOx": "NOx_mean_study",
            "O3": "O3_mean_study",
        }.get(poll)
        agg["PollMean_c"] = np.nan
        if cmean and cmean in agg.columns:
            pm = agg[cmean].astype(float)
            if pm.notna().sum() >= 4:
                agg["PollMean_c"] = (pm - pm.mean()).fillna(0)
        agg["FU_c"] = (
            agg["Followup_years"].astype(float) - agg["Followup_years"].astype(float).mean()
        ).fillna(0)
        mods = [
            ("Year_centered", "Year_c"),
            ("Long_term", "Long_term"),
            ("Sample_size_log_c", "logN_c"),
            ("PollutantMean_c", "PollMean_c"),
            ("Followup_c", "FU_c"),
            ("UK_vs_other", "UK"),
            ("Italy_vs_other", "Italy"),
            ("Poland_vs_other", "Poland"),
            ("Nordic_vs_other", "Nordic"),
            ("Hosp_vs_other", "Hosp"),
            ("Incid_vs_other", "Incid"),
        ]
        t2n = reml_tau2(y, v)
        for nm, col in mods:
            xv = agg[col].astype(float).values
            if np.std(xv) < 1e-9:
                continue
            mr = metareg(y, v, np.column_stack([np.ones(k), xv]))
            if mr is None:
                continue
            R2 = max(0.0, 1 - mr["tau2"] / t2n) * 100 if t2n > 0 else 0.0
            pp = permutation_p(y, v, xv, 1000)
            uni.append(
                dict(
                    Pool=name,
                    Moderator=nm,
                    k=k,
                    b_slope=mr["beta"][1],
                    SE_HKSJ=mr["se_b_hksj"][1],
                    p_HKSJ=mr["p_hksj"][1],
                    p_perm=pp,
                    RR_per_unit=math.exp(mr["beta"][1]),
                    R2_pct=R2,
                    AIC=mr["AIC"],
                )
            )
            if (
                nm in ("Year_centered", "Sample_size_log_c", "PollutantMean_c", "Followup_c")
                and agg[col].notna().sum() >= 5
            ):
                bubble(
                    agg.assign(_m=xv),
                    name,
                    "_m",
                    FIG / f"bubble_{name.replace('/','_')}_{nm}.png",
                    nm,
                )
        if k >= 10:
            cand = [m for m in mods if np.std(agg[m[1]].astype(float).values) > 1e-9]
            bm = []
            for sz in range(1, min(4, k // 4 + 1)):
                for combo in combinations(cand, sz):
                    X = np.column_stack(
                        [np.ones(k)] + [agg[c[1]].astype(float).values for c in combo]
                    )
                    if np.linalg.matrix_rank(X) < X.shape[1]:
                        continue
                    mr = metareg(y, v, X)
                    if mr is None:
                        continue
                    R2 = max(0.0, 1 - mr["tau2"] / t2n) * 100 if t2n > 0 else 0.0
                    bm.append((mr["AIC"], combo, mr, R2))
            bm.sort(key=lambda t: t[0])
            for rk, (aic, combo, mr, R2) in enumerate(bm[:5], 1):
                multi.append(
                    dict(
                        Pool=name,
                        AIC_rank=rk,
                        AIC=aic,
                        Moderators="; ".join(c[0] for c in combo),
                        k=k,
                        coefs="; ".join(
                            f"{c[0]}: b={mr['beta'][i+1]:.4f}(p={mr['p_hksj'][i+1]:.3g})"
                            for i, c in enumerate(combo)
                        ),
                        R2_pct=R2,
                    )
                )
        # trim-fill + PET/PEESE for main CVD/resp pools
        if (poll, oc) in [
            ("PM2.5", "CVD"),
            ("PM10", "CVD"),
            ("NO2", "CVD"),
            ("PM2.5", "Respiratory"),
        ]:
            t = trim_fill(y, v)
            pp = pet_peese(y, se)
            tf.append(
                dict(
                    Pool=name,
                    k=k,
                    L0=t["L0"] if t else None,
                    RR_orig=math.exp(t["pooled_orig"]) if t else None,
                    RR_trimfill=math.exp(t["pooled_adj"]) if t else None,
                    CI_trimfill=(
                        f"{math.exp(t['ci_low_adj']):.3f}-{math.exp(t['ci_high_adj']):.3f}"
                        if t
                        else None
                    ),
                    PET_RR=pp["PET_RR"],
                    PET_p=pp["PET_p"],
                    PEESE_RR=pp["PEESE_RR"],
                    PEESE_p=pp["PEESE_p"],
                )
            )
            fig, ax = plt.subplots(figsize=(6, 5))
            ax.scatter(y, se, color="#0b6e9c", s=40, label="observed")
            if t and t["L0"] > 0:
                ax.scatter(
                    t["y_imputed"],
                    t["v_imputed"] ** 0.5,
                    color="red",
                    marker="x",
                    s=60,
                    label=f'imputed (k={t["L0"]})',
                )
            ax.invert_yaxis()
            ax.axvline(0, ls="--", c="black", alpha=0.5, lw=0.7)
            if t:
                ax.axvline(
                    t["pooled_adj"], ls="-", c="red", alpha=0.5, lw=1, label="trim-fill pool"
                )
            ax.set_xlabel("ln(RR)")
            ax.set_ylabel("SE")
            ax.set_title(f"Trim-and-fill: {name}", fontsize=10)
            ax.legend(fontsize=8)
            plt.tight_layout()
            plt.savefig(FIG / f"trimfill_{name.replace('/','_')}.png", dpi=140)
            plt.close()
            baujat_plot(agg, name, FIG / f"baujat_{name.replace('/','_')}.png")

    # ---- fine stratification ----
    for (poll, sub), grp in dm.groupby(["Pollutant", "Outcome_subtype"]):
        if sub in ("Total_CVD", "Total_Resp") or pd.isna(sub):
            continue
        agg = aggregate(grp, broad=False)
        k = len(agg)
        name = f"{poll}_{sub}"
        if k < 3:
            pools.append(
                dict(
                    Stratum="Fine",
                    Pollutant=poll,
                    OutcomeCategory="",
                    Outcome_subtype=sub,
                    k=k,
                    skipped=True,
                )
            )
            continue
        y = agg["lnRR"].values
        v = agg["var"].values
        res = re_hksj(y, v)
        pools.append(
            dict(
                Stratum="Fine",
                Pollutant=poll,
                OutcomeCategory="",
                Outcome_subtype=sub,
                k=k,
                RR=math.exp(res["pooled"]),
                RR_low=math.exp(res["ci_low"]),
                RR_high=math.exp(res["ci_high"]),
                tau2=res["tau2"],
                I2=res["I2"],
                Q=res["Q"],
                p_Q=res["p_Q"],
                PI_low=math.exp(res["pi_low"]),
                PI_high=math.exp(res["pi_high"]),
                p_egger=egger(y, agg["SE"].values),
            )
        )
        forest(agg, name, res, FIG / f"forest_fine_{name.replace('/','_')}.png")

    # ---- decision curve (PM2.5-CVD) ----
    pm25 = dm[(dm.Pollutant == "PM2.5") & (dm.OutcomeCategory == "CVD")]
    agg = aggregate(pm25, broad=True)
    res = re_hksj(agg["lnRR"].values, agg["var"].values)
    lnrr_ug = res["pooled"] / 10.0
    se_ug = res["se_hksj"] / 10.0
    dc = decision_curve(lnrr_ug, se_ug)
    dc.to_csv(WS / "decision_curve_v7.csv", index=False)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.plot(dc.Target_PM25, dc.Expected_RRR_pct, "-", color="#1f4e79", lw=2.2)
    ax.fill_between(
        dc.Target_PM25, dc.CI_low_pct, dc.CI_high_pct, alpha=0.2, color="#1f4e79", label="95% CI"
    )
    _ym = ax.get_ylim()[1]
    for xv, lab in [(5, "WHO 2021"), (10, "WHO 2005"), (25, "EU 2008")]:
        ax.axvline(xv, ls="--", c="#888888", alpha=0.7, lw=1.1)
        ax.text(
            xv,
            _ym * 0.97,
            "  " + lab,
            rotation=90,
            fontsize=9,
            va="top",
            ha="left",
            color="#555555",
        )
    ax.axhline(0, c="black", lw=0.8)
    ax.grid(ls=":", alpha=0.4)
    ax.set_xlabel("Target PM2.5 concentration (µg/m³)")
    ax.set_ylabel("Expected reduction in CVD morbidity (%)")
    ax.set_title(
        "Decision-curve analysis: PM2.5 and cardiovascular morbidity",
        fontsize=12.5,
        fontweight="bold",
    )
    ax.legend(fontsize=9)
    plt.tight_layout()
    plt.savefig(FIG / "decision_curve_PM25_CVD.png", dpi=200)
    plt.close()

    # ---- quick risk-of-bias sensitivity: modelled exposure + cohort design = Low ----
    # (the reviewer-based ROBINS-E sensitivity is in sensitivity_robins_e.py)
    def rob_overall(r):
        em = str(r.get("ExposureModel", "")).lower()
        d = str(r.get("Design", "")).lower()
        ex = (
            "Low"
            if any(
                x in em
                for x in [
                    "lur",
                    "escape",
                    "dispersion",
                    "dehm",
                    "random forest",
                    "satellite",
                    "spatiotemporal",
                    "farm",
                ]
            )
            else "Moderate"
        )
        cf = "Low" if ("cohort" in d) else "Moderate"
        return "Low" if ex == "Low" and cf == "Low" else "Moderate"

    dm["RoB"] = dm.apply(rob_overall, axis=1)
    for (poll, oc), grp in dm[dm.RoB.isin(["Low", "Moderate"])].groupby(
        ["Pollutant", "OutcomeCategory"]
    ):
        agg = aggregate(grp, broad=True)
        k = len(agg)
        if k < 3:
            continue
        res = re_hksj(agg["lnRR"].values, agg["var"].values)
        sens.append(
            dict(
                Pollutant=poll,
                OutcomeCategory=oc,
                k_LowMod=k,
                RR=math.exp(res["pooled"]),
                CI=f"{math.exp(res['ci_low']):.3f}-{math.exp(res['ci_high']):.3f}",
                I2=res["I2"],
                tau2=res["tau2"],
            )
        )

    # ---- save ----
    pd.DataFrame(pools).to_csv(
        WS / "meta_results_v7.csv", index=False, quoting=csv.QUOTE_ALL, escapechar="\\"
    )
    pd.DataFrame(uni).to_csv(
        WS / "metareg_v7_univariate.csv", index=False, quoting=csv.QUOTE_ALL, escapechar="\\"
    )
    pd.DataFrame(multi).to_csv(
        WS / "metareg_v7_multivariate.csv", index=False, quoting=csv.QUOTE_ALL, escapechar="\\"
    )
    pd.DataFrame(three).to_csv(WS / "three_level_v7.csv", index=False)
    pd.DataFrame(tf).to_csv(WS / "trimfill_petpeese_v7.csv", index=False)
    pd.DataFrame(evals).to_csv(WS / "evalue_v7.csv", index=False)
    pd.DataFrame(rob).to_csv(WS / "robma_v7.csv", index=False)
    pd.DataFrame(lim).to_csv(WS / "limit_metaanalysis_v7.csv", index=False)
    pd.DataFrame(dois).to_csv(WS / "doi_lfk_v7.csv", index=False)
    pd.DataFrame(galb).to_csv(WS / "galbraith_v7.csv", index=False)
    pd.DataFrame(sens).to_csv(WS / "sensitivity_LowMod_v7.csv", index=False)
    df.to_csv(WS / "effects_harmonised_v7.csv", index=False)
    print(
        "Broad+fine pools:",
        len(pools),
        " uni-metareg:",
        len(uni),
        " multi:",
        len(multi),
        " 3level:",
        len(three),
    )
    print("\n=== MAIN BROAD POOLS (k>=3) ===")
    pp = pd.DataFrame([p for p in pools if p.get("Stratum") == "Broad" and not p.get("skipped")])
    for _, r in pp.iterrows():
        print(
            f"  {r['Pollutant']:7s} {r['OutcomeCategory']:11s} k={int(r['k']):2d}  RR={r['RR']:.3f} ({r['RR_low']:.3f}-{r['RR_high']:.3f})  I2={r['I2']:.0f}%  Egger p={r['p_egger'] if r['p_egger'] is not None else float('nan'):.3f}"
        )


if __name__ == "__main__":
    main()
