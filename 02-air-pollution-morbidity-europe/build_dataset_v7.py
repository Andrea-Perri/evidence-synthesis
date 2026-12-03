"""
Build effects_curated_v7.csv = effects_curated_v6.csv + 4 Italian BEEP/BIGEPI studies added
after the search update (values transcribed from the full texts):
  - Stafoggia 2022 (national, short-term, CVD hospitalisations)         Eur Heart J / ESC 2022
  - Renzi    2022 (national, short-term, respiratory hospitalisations)  Sci Total Environ 2022
  - Fasola   2021 (Pisa, short-term case-crossover, CVD hospitalisations) IJERPH 2021
  - Strippoli 2023 (5-city LMS cohort, long-term, CHD & stroke incidence) E&P 2023 BIGEPI suppl.
Adds one column 'IsTotal' (1 = study-level overall estimate for the broad pollutant x category pool;
0 = subtype-specific estimate, used only in fine stratification). All pre-existing rows -> IsTotal=0
so the broad-pool behaviour for old studies is identical to the previous analysis.
"""

from pathlib import Path

import numpy as np
import pandas as pd

WS = (
    Path(__file__).resolve().parent / "data"
)  # in: effects_curated_v6.csv, out: effects_curated_v7.csv
df6 = pd.read_csv(WS / "effects_curated_v6.csv")
df6["IsTotal"] = 0  # old rows: behave exactly as before

SCHEMA = list(df6.columns)  # 33 cols + IsTotal


def row(**k):
    r = {c: np.nan for c in SCHEMA}
    r.update(k)
    return r


new = []

# ---------------------------------------------------------------- STAFOGGIA 2022
staf = dict(
    Article_num=201,
    Author="Stafoggia M et al.",
    Year=2022,
    Country="Italy (national)",
    Design="Time-series Poisson",
    Term="Short",
    ExposureModel="Satellite spatiotemporal RF model (BEEP)",
    OutcomeType="Hospital admission",
    Measure="RR",
    Increment=10.0,
    Lag="lag 0–5",
    N_total=2154810.0,
    Sample_size_num=2154810.0,
    Outcome_type_class="Hospitalisation/ED",
    ExposureModel_class="LUR",
    Country_group="Italy",
    PM25_mean_study=np.nan,
    PM10_mean_study=np.nan,
    NO2_mean_study=np.nan,
    NOx_mean_study=np.nan,
    O3_mean_study=np.nan,
    Followup_years=np.nan,
    SourceCohort="BEEP Italy national",
    StudyID="Stafoggia_2022_CVD",
    Note="National time-series, 2 154 810 acute CVD admissions 2013-2015, lag 0-5 per 10 µg/m³.",
)
for poll, oc, sub, tot, v, lo, hi in [
    ("PM10", "Total CVD", "Total_CVD", 1, 1.0055, 1.0032, 1.0077),
    ("PM2.5", "Total CVD", "Total_CVD", 1, 1.0097, 1.0067, 1.0127),
    ("PM10", "Heart failure", "Heart_failure", 0, 1.0170, 1.0128, 1.0213),
    ("PM2.5", "Heart failure", "Heart_failure", 0, 1.0266, 1.0209, 1.0323),
    ("PM10", "Ischaemic heart disease", "MI/ACS", 0, 1.0043, 1.0001, 1.0085),
    ("PM2.5", "Ischaemic heart disease", "MI/ACS", 0, 1.0084, 1.0029, 1.0139),
    ("PM10", "Ischaemic stroke", "Stroke", 0, 1.0040, 0.9997, 1.0084),
    ("PM2.5", "Ischaemic stroke", "Stroke", 0, 1.0057, 0.9998, 1.0115),
]:
    new.append(
        row(
            **staf,
            Pollutant=poll,
            Outcome=poll + " " + ("CVD" if "CVD" in sub else sub),
            OutcomeCategory="CVD",
            Subgroup="Overall (lag 0-5)",
            Value=v,
            CI_low=lo,
            CI_high=hi,
            Outcome_subtype=sub,
            IsTotal=tot,
        )
    )

# ---------------------------------------------------------------- RENZI 2022
ren = dict(
    Article_num=202,
    Author="Renzi M et al.",
    Year=2022,
    Country="Italy (national)",
    Design="Time-series Poisson",
    Term="Short",
    ExposureModel="Satellite spatiotemporal model (BEEP)",
    OutcomeType="Hospital admission",
    Measure="RR",
    Increment=10.0,
    Lag="lag 0–5",
    N_total=4154887.0,
    Sample_size_num=4154887.0,
    Outcome_type_class="Hospitalisation/ED",
    ExposureModel_class="LUR",
    Country_group="Italy",
    PM25_mean_study=17.0,
    PM10_mean_study=23.3,
    NO2_mean_study=np.nan,
    NOx_mean_study=np.nan,
    O3_mean_study=np.nan,
    Followup_years=np.nan,
    SourceCohort="BEEP Italy national",
    StudyID="Renzi_2022_Resp",
    Note="National time-series, 4 154 887 respiratory admissions 2006-2015, lag 0-5 per 10 µg/m³.",
)
for poll, out, sub, tot, v, lo, hi in [
    ("PM10", "Total respiratory", "Total_Resp", 1, 1.0120, 1.0092, 1.0149),
    ("PM2.5", "Total respiratory", "Total_Resp", 1, 1.0122, 1.0076, 1.0168),
    ("PM10", "COPD", "COPD", 0, 1.0149, 1.0093, 1.0205),
    ("PM2.5", "COPD", "COPD", 0, 1.0184, 1.0076, 1.0293),
    ("PM10", "Asthma", "Asthma", 0, 1.0149, 1.0051, 1.0248),
    ("PM2.5", "Asthma", "Asthma", 0, 1.0111, 0.9712, 1.0525),
    ("PM10", "LRTI", "LRI/Pneumonia", 0, 1.0159, 1.0122, 1.0196),
    ("PM2.5", "LRTI", "LRI/Pneumonia", 0, 1.0134, 1.0072, 1.0195),
]:
    new.append(
        row(
            **ren,
            Pollutant=poll,
            Outcome=out,
            OutcomeCategory="Respiratory",
            Subgroup="Overall (lag 0-5)",
            Value=v,
            CI_low=lo,
            CI_high=hi,
            Outcome_subtype=sub,
            IsTotal=tot,
        )
    )

# ---------------------------------------------------------------- FASOLA 2021 (Pisa, case-crossover)
fas = dict(
    Article_num=203,
    Author="Fasola S et al.",
    Year=2021,
    Country="Italy (Pisa)",
    Design="Case-crossover",
    Term="Short",
    ExposureModel="Random forest ML (BEEP)",
    OutcomeType="Hospital admission",
    Measure="OR",
    Increment=10.0,
    Lag="lag 0",
    N_total=137.0,
    Sample_size_num=1585.0,
    Outcome_type_class="Hospitalisation/ED",
    ExposureModel_class="LUR",
    Country_group="Italy",
    PM25_mean_study=16.0,
    PM10_mean_study=31.0,
    NO2_mean_study=27.0,
    NOx_mean_study=np.nan,
    O3_mean_study=np.nan,
    Followup_years=np.nan,
    SourceCohort="Pisa Italy",
    StudyID="Fasola_2021_CVDPisa",
    Note="Pisa case-crossover, CV hospitalisations, lag 0, per 10 µg/m³ (1km PM, 200m NO2).",
)
for poll, v, lo, hi in [
    ("PM10", 1.137, 1.023, 1.264),
    ("PM2.5", 1.273, 1.053, 1.540),
    ("NO2", 1.477, 1.058, 2.061),
]:
    new.append(
        row(
            **fas,
            Pollutant=poll,
            Outcome="CV hospitalisation (ICD-9 390-459)",
            OutcomeCategory="CVD",
            Subgroup="Overall (lag 0)",
            Value=v,
            CI_low=lo,
            CI_high=hi,
            Outcome_subtype="Total_CVD",
            IsTotal=1,
        )
    )

# ---------------------------------------------------------------- STRIPPOLI 2023 (LMS cohort, long-term)
strip = dict(
    Article_num=204,
    Author="Strippoli E et al.",
    Year=2023,
    Country="Italy (5 cities LMS)",
    Design="Cohort",
    Term="Long",
    ExposureModel="Satellite spatiotemporal (BEEP) + FARM dispersion",
    OutcomeType="Incidence",
    Measure="HR",
    Lag="Long-term mean",
    N_total=2655945.0,
    Sample_size_num=2655945.0,
    Outcome_type_class="Incidence",
    ExposureModel_class="Dispersion/CTM",
    Country_group="Italy",
    PM25_mean_study=np.nan,
    PM10_mean_study=np.nan,
    NO2_mean_study=np.nan,
    NOx_mean_study=np.nan,
    O3_mean_study=np.nan,
    Followup_years=7.0,
    SourceCohort="LMS Italy",
    StudyID="Strippoli_2023_LMS",
    Note="Longitudinal Metropolitan Studies meta-analysis, Model 3 (fully adjusted).",
)
for poll, out, sub, incr, v, lo, hi in [
    ("PM10", "CHD incidence", "MI/ACS", 5.0, 0.984, 0.967, 1.002),
    (
        "PM2.5",
        "CHD incidence",
        "MI/ACS",
        1.0,
        0.995,
        0.989,
        1.001,
    ),  # per 1 µg/m³ -> heavily extrapolated, auto-excluded
    ("NO2", "CHD incidence", "MI/ACS", 10.0, 0.992, 0.982, 1.003),
    ("O3", "CHD incidence", "MI/ACS", 5.0, 1.034, 1.020, 1.048),
    ("PM10", "Stroke incidence", "Stroke", 5.0, 1.017, 0.987, 1.047),
    (
        "PM2.5",
        "Stroke incidence",
        "Stroke",
        1.0,
        1.004,
        0.988,
        1.020,
    ),  # per 1 µg/m³ -> heavily extrapolated, auto-excluded
    ("NO2", "Stroke incidence", "Stroke", 10.0, 1.006, 0.970, 1.044),
    ("O3", "Stroke incidence", "Stroke", 5.0, 0.989, 0.970, 1.008),
]:
    new.append(
        row(
            **strip,
            Pollutant=poll,
            Outcome=out,
            OutcomeCategory="CVD",
            Subgroup="Model 3 random-effects",
            Value=v,
            CI_low=lo,
            CI_high=hi,
            Increment=incr,
            Outcome_subtype=sub,
            IsTotal=0,
        )
    )

df_new = pd.DataFrame(new)[SCHEMA]
df7 = pd.concat([df6, df_new], ignore_index=True)
df7.to_csv(WS / "effects_curated_v7.csv", index=False)

print(f"v6 rows={len(df6)}  new rows={len(df_new)}  v7 rows={len(df7)}")
print("New studies:", df_new["StudyID"].nunique(), "=>", sorted(df_new["StudyID"].unique()))
print("v7 unique studies (StudyID):", df7["StudyID"].nunique())
print(
    "v7 unique articles (Author+Year):",
    df7.assign(k=df7.Author.astype(str) + "_" + df7.Year.astype(str)).k.nunique(),
)
print(
    "New CVD effects:",
    (df_new.OutcomeCategory == "CVD").sum(),
    "| New Respiratory effects:",
    (df_new.OutcomeCategory == "Respiratory").sum(),
)
