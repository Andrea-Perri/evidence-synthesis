# Data dictionary

All files are UTF-8, comma-separated, with a header row. Missing values are empty cells; `NR` means "not reported in the source article".

## data/studies.csv: one row per full-text-assessed study (85 rows)

| Column | Description |
|---|---|
| study_id | Stable study identifier (R001–R092); used to link all files |
| first_author, year | First author surname and publication year |
| include | Eligibility: Y (included) / N (excluded) |
| exclusion_reason | Reason for exclusion when include = N |
| levels | Semicolon-separated experimental levels: in_vitro; ex_vivo; in_vivo; clinical |
| species | human / mouse / rat / guinea_pig / pig / other |
| strain | Animal strain, or cell line / primary cell type for in vitro work |
| sex | male / female / both / NR |
| age_group | juvenile (rodents < 6 weeks, pups) / adult / NR; for humans children / adults / NR |
| model_summary | Free-text summary of the experimental model |
| stimulus_category | allergic / viral / mixed / other |
| stimulus | Stimulus as described by the authors (e.g. OVA, HDM, RSV A2) |
| res_source_purity | Resveratrol source and purity as reported |
| res_doses | Semicolon-separated list of all resveratrol doses tested |
| res_dose_unit | Unit of res_doses (mg/kg, mg/kg/day, µM, µg/mL, mg …) |
| route | oral_gavage / diet / ip / intranasal / inhaled / sc / in_vitro_medium / topical_nasal |
| timing | Timing as reported (see outcomes.csv for the recoded timing used in the analysis) |
| duration | Duration of treatment |
| comparator | Control group(s) |
| n_per_group | Group size(s) as reported |
| randomization, blinding, sample_size_calc | Reporting-quality items: yes / no / NR |
| conflict_funding | Funding and conflict-of-interest statement as reported |
| notes | Extractor and verifier notes |

## data/outcomes.csv: one row per experiment × resveratrol arm × outcome × time point (1,388 rows)

Every row compares a resveratrol arm with the stimulated (stimulus + vehicle) control of the same experiment.

| Column | Description |
|---|---|
| row_id | Stable row identifier (`study_id-NNN`; rows added in the third verification round `study_id-Axx`) |
| study_id, first_author, year | Link to studies.csv |
| include_study | Eligibility of the parent study (copied from studies.csv) |
| experiment | Short label of the experiment (e.g. "Fig2 OVA mice") |
| level | in_vitro / ex_vivo / in_vivo / clinical |
| species, cell_or_tissue | Species and cell type or tissue |
| stimulus_category, stimulus | As in studies.csv, per experiment |
| res_dose, res_dose_unit | Dose of this resveratrol arm |
| route | Route of administration of this arm |
| timing | Recoded with a single rule: prophylactic (resveratrol starts before first sensitisation or infection); co-treatment (during challenge or with the inoculum); therapeutic (after disease is established, ≥1 h after infection); pretreatment_in_vitro (before the stimulus, in vitro); NR |
| outcome_domain | Controlled vocabulary: Th2_cytokine, Th1_Th17_cytokine, proinflammatory_cytokine, alarmin, Treg_IL10, IgE_antibody, inflammatory_cells, AHR, histology_inflammation, mucus_goblet, remodeling, oxidative_stress, SIRT1_axis, NFkB_MAPK, autophagy_apoptosis, viral_load, interferon_antiviral, mast_cell_degranulation, symptoms_clinical, other |
| outcome | Outcome as reported (marker, assay, condition) |
| matrix | BALF / serum / lung_tissue / nasal_lavage / supernatant / cell_lysate / whole_lung / clinical … |
| unit | Unit of measurement |
| n_ctrl, n_res | Group sizes of stimulated control and resveratrol arm |
| mean_ctrl, mean_res | Means of stimulated control and resveratrol arm |
| disp_ctrl, disp_res | Dispersion of control and resveratrol arm |
| disp_type | SD / SEM / CI95 / IQR / NR |
| mean_unstim | Mean of the unstimulated (naive) control, when available |
| data_source | text / table / figure_estimate (read from the figure, calibrated on axis ticks) / not_reported |
| figure_table | Figure or table of the source article |
| direction | Direction of the resveratrol arm vs the stimulated control: decrease / increase / no_change |
| significance | sig / ns / NR |
| p_value | P value as reported |
| notes | Extractor and verifier notes |
| pct_change_vs_ctrl | Derived: 100 × (mean_res − mean_ctrl) / |mean_ctrl| |
| pct_reversal | Derived: 100 × (mean_ctrl − mean_res) / (mean_ctrl − mean_unstim), fraction of the stimulus-induced change reversed (only when mean_unstim is available) |
| hedges_g | Derived: standardised mean difference (resveratrol − control), SEM converted to SD as SEM·√n; empty when n or dispersion is missing |
| analysis_set | primary (used to fit the model) / sensitivity (external validation and sensitivity analyses only) / excluded (retained for transparency, not analysed) |
| round3_flag | Change made during the third verification round or reason for exclusion: modified_round3; added_round3_C; D1_invalid_control; D1_stimulus_other; D3_duplicate_population; D3_same_trial_as_R079; replaced_by_timepoint_rows; outcome_outside_model_domains; interferon_pathway_not_encoded; ambiguous_marker_flagged_for_audit; supplementary_file_not_retrieved |

Decision rules D1–D6 referred to in `round3_flag` and in `supporting/decisions_D1_D6_log.csv`:
D1 rows without a valid comparison with the stimulated control → excluded; D2 clinical studies and the in vivo study with an impure extract → sensitivity set; D3 one population, one outcome, one time point (duplicate trial reports excluded); D4 timing recoded with the single rule above; D5 missing rows identified by a verifier added and included in the audit sample; D6 numerical and factual corrections accepted, changes of dispersion type inferred from graphs rejected (the authors' statement prevails).

## data/syrcle/*.json: SYRCLE risk-of-bias judgements for the 49 in vivo studies

One object per study: `study_id` and domains `D1`–`D10`, each with `j` (Low / High / Unclear) and `why` (supporting quotation or reason). The same content in tabular form is in `supporting/syrcle_judgements.csv`.

## data/supporting/

| File | Content |
|---|---|
| search_screening.csv | All 265 unique records of the database search (23 October 2026) and the record identified by other methods, with screening decision and reason |
| verification_summary.csv | Per study: rows after verification, corrections, additions, deletions, eligibility changes |
| verification_log.csv | Row-level log of every change made during verification (field, old value, new value, reason) |
| decisions_D1_D6_log.csv | Row-level log of the application of decision rules D1–D6 |
| audit.csv | Independent audit: blind re-extraction of 194 sampled rows, comparison with stored values (values_concordant, direction_agree, significance_agree, ok_comparator, ok_arm, ok_node), auditor comments and adjudication |
| syrcle_judgements.csv | SYRCLE judgements and reasons, one row per in vivo study |

## out/ (generated by run_all.py; reference copies included)

| File | Content |
|---|---|
| rows_derived.csv | Primary-set rows with network node, orientation, metric (reversal / relative / qualitative), benefit value x, fuzzy memberships mu_none … mu_large, standardised dose, human-equivalent doses, dose band, timing and route context |
| results.json | Evidence base, node table, KER tables, network queries, LOSO validation, Hedges' g, dose translation, sensitivity analyses |
| robustness.json | Metric agreement and metric-specific refits, within-study dose contrasts, clinical trials by formulation, routes |
| extra.json | SYRCLE-based sensitivity analyses, additional exclusions, Egger tests |
| loso_records.json | Every leave-one-study-out prediction with its Brier score |
| dose_arms.json, invitro_conc.json, within_study_dose.json, syrcle.json, meta.json | Intermediate tables used by the figures |
