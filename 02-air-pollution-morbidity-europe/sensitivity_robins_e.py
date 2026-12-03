"""
Sensitivity analysis: primary pools after removing studies rated High / Very high
risk of bias with ROBINS-E.

Input  (data/): effects_curated_v7.csv, robinse_v7.csv (one row per study, column Overall)
Output (output/): sensitivity_robinse_v7.csv
"""

import csv
import math
import re as rx
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WS = HERE / "data"
OUT = HERE / "output"
OUT.mkdir(exist_ok=True)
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
tcrit = lambda df: 1.959964 if df >= 16 else TCR.get(df, 2.2)


def reml(y, v, mx=500, tol=1e-10):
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
    t2 = reml(y, v)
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
    return dict(k=k, RR=math.exp(mu), lo=math.exp(mu - tc * seh), hi=math.exp(mu + tc * seh), I2=I2)


def harm(r):
    ln = math.log(r.Value)
    se = (math.log(r.CI_high) - math.log(r.CI_low)) / (2 * 1.959964)
    s = (1.0 if r.Pollutant == "BC" else 10.0) / r.Increment
    return ln * s, abs(se * s), s


# ROBINS-E overall judgement keyed by (surname, year), matched loosely because study labels
# in the RoB sheet ("Stafoggia et al. (2022)") differ from the extraction sheet ("Stafoggia M et al.")
rob = {}
for r in csv.DictReader(open(WS / "robinse_v7.csv")):
    m = rx.search(r"(\d{4})", r["Study"])
    yr = m.group(1) if m else ""
    sn = [
        t.strip(",.").lower()
        for t in rx.sub(r"\(.*?\)", "", r["Study"]).split()
        if len(t) > 2 and t[0].isupper()
    ]
    for s in sn:
        rob[(s, yr)] = r["Overall"]


def overall_of(author, year):
    sn = author.split(",")[0].split()[0].lower()
    return rob.get((sn, str(year)), "Some concerns")


df = pd.read_csv(WS / "effects_curated_v7.csv")
Hh = df.apply(lambda r: pd.Series(harm(r)), axis=1)
df["lnRR"] = Hh[0]
df["SE"] = Hh[1]
df["scale"] = Hh[2]
df["var"] = df.SE**2
df["ak"] = df.apply(
    lambda r: str(r.Author).split(",")[0].split()[0] + "_" + str(int(r.Year)), axis=1
)
df["rob"] = df.apply(lambda r: overall_of(r.Author, int(r.Year)), axis=1)
dm = df[df.scale.abs() <= 5].copy()


def pool(sub):
    parts = []
    for ak, gg in sub.groupby("ak"):
        gsel = gg[gg.IsTotal == 1] if (gg.IsTotal == 1).any() else gg
        w = 1 / gsel["var"]
        parts.append(((w * gsel.lnRR).sum() / w.sum(), 1 / w.sum()))
    if len(parts) < 3:
        return None
    return re([y for y, v in parts], [v for y, v in parts])


out = []
for poll, oc in [
    ("PM2.5", "CVD"),
    ("PM10", "CVD"),
    ("NO2", "CVD"),
    ("NOx", "CVD"),
    ("PM2.5", "Respiratory"),
    ("PM10", "Respiratory"),
    ("NO2", "Respiratory"),
    ("O3", "Respiratory"),
]:
    sub = dm[
        (dm.Pollutant == poll) & (dm.OutcomeCategory == oc) & (~dm.rob.isin(["High", "Very high"]))
    ]
    r = pool(sub)
    if r:
        out.append(
            [poll, oc, r["k"], f"{r['RR']:.2f}", f"{r['lo']:.2f}–{r['hi']:.2f}", f"{r['I2']:.0f}"]
        )
    else:
        out.append([poll, oc, sub.ak.nunique(), "-", "(<3 after exclusion)", ""])
with open(OUT / "sensitivity_robinse_v7.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["Pollutant", "Outcome", "k", "RR", "CI", "I2"])
    w.writerows(out)
print("Sensitivity excluding ROBINS-E High (Low + Some concerns only):")
for o in out:
    print("  ", o)
