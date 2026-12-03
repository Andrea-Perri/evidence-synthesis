"""
Pools stratified by exposure window (long-term cohorts vs short-term time-series), and a check
of how many estimates come with ordered exposure categories (dose-response feasibility).

Input (data/): effects_curated_v7.csv. Output: printed tables.
"""

import math
from pathlib import Path

import numpy as np
import pandas as pd

WS = Path(__file__).resolve().parent / "data"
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
    13: 2.16,
    14: 2.145,
    15: 2.131,
}


def tcrit(df):
    return 1.959964 if df >= 16 else TCR.get(df, 2.2)


def reml_tau2(y, v, mx=500, tol=1e-10):
    y = np.asarray(y)
    v = np.asarray(v)
    k = len(y)
    if k < 2:
        return 0.0
    w = 1 / v
    yb = (w * y).sum() / w.sum()
    Q = (w * (y - yb) ** 2).sum()
    c = w.sum() - (w**2).sum() / w.sum()
    t2 = max(0, (Q - (k - 1)) / c) if c > 0 else 0
    for _ in range(mx):
        ws = 1 / (v + t2)
        nt = max(
            0,
            ((ws**2 * ((y - (ws * y).sum() / ws.sum()) ** 2 - v)).sum() + 1 / ws.sum())
            / (ws**2).sum(),
        )
        if abs(nt - t2) < tol:
            t2 = nt
            break
        t2 = nt
    return t2


def re(y, v):
    y = np.asarray(y)
    v = np.asarray(v)
    k = len(y)
    t2 = reml_tau2(y, v)
    ws = 1 / (v + t2)
    mu = (ws * y).sum() / ws.sum()
    se = 1 / math.sqrt(ws.sum())
    wfe = 1 / v
    yb = (wfe * y).sum() / wfe.sum()
    Q = (wfe * (y - yb) ** 2).sum()
    I2 = max(0, (Q - (k - 1)) / Q) * 100 if Q > 0 else 0
    q = (ws * (y - mu) ** 2).sum() / (k - 1) if k > 1 else 1
    seh = max(math.sqrt(q / ws.sum()), se) if k > 1 else se
    tc = tcrit(k - 1)
    return dict(
        k=k, RR=math.exp(mu), lo=math.exp(mu - tc * seh), hi=math.exp(mu + tc * seh), I2=I2, tau2=t2
    )


def harm(r):
    ln = math.log(r.Value)
    se = (math.log(r.CI_high) - math.log(r.CI_low)) / (2 * 1.959964)
    s = (1.0 if r.Pollutant == "BC" else 10.0) / r.Increment
    return ln * s, abs(se * s), s


df = pd.read_csv(WS / "effects_curated_v7.csv")
H = df.apply(lambda r: pd.Series(harm(r)), axis=1)
df["lnRR"] = H[0]
df["SE"] = H[1]
df["scale"] = H[2]
df["var"] = df.SE**2
df["ak"] = df.apply(
    lambda r: str(r.Author).split(",")[0].split()[0] + "_" + str(int(r.Year)), axis=1
)
dm = df[df.scale.abs() <= 5].copy()


def studyagg(g):
    parts = []
    for ak, gg in g.groupby("ak"):
        gsel = gg[gg.IsTotal == 1] if (gg.IsTotal == 1).any() else gg
        w = 1 / gsel["var"]
        parts.append(((w * gsel.lnRR).sum() / w.sum(), 1 / w.sum(), gsel.Term.iloc[0]))
    return parts


print("=== EXPOSURE-WINDOW–STRATIFIED POOLS (per 10 µg/m³) ===")
for poll, oc in [
    ("PM2.5", "CVD"),
    ("PM10", "CVD"),
    ("NO2", "CVD"),
    ("PM2.5", "Respiratory"),
    ("PM10", "Respiratory"),
]:
    sub = dm[(dm.Pollutant == poll) & (dm.OutcomeCategory == oc)]
    pts = studyagg(sub)
    for term in ["Long", "Short"]:
        sel = [(y, v) for y, v, t in pts if t == term]
        if len(sel) >= 3:
            r = re([y for y, v in sel], [v for y, v in sel])
            print(
                f"  {poll:6s} {oc:11s} {term:5s}: k={r['k']:2d} RR={r['RR']:.3f} ({r['lo']:.3f}-{r['hi']:.3f}) I2={r['I2']:.0f}%"
            )
        else:
            print(f"  {poll:6s} {oc:11s} {term:5s}: k={len(sel)} (<3, not pooled)")
print()
print(
    "=== DOSE-RESPONSE feasibility: studies with ordered exposure categories (Q/tertile/quintile) ==="
)
sg = df.Subgroup.astype(str).str.lower()
mask = sg.str.contains("q1|q2|q3|q4|q5|quartile|quintile|tertile|tercile", regex=True, na=False)
print("rows with ordered-category subgroups:", int(mask.sum()))
if mask.sum():
    print(df[mask][["Author", "Year", "Pollutant", "Outcome", "Subgroup"]].to_string())
