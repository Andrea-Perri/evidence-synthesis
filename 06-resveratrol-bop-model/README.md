# Resveratrol in allergic and viral airway inflammation: a fuzzy-Bayesian beneficial outcome pathway

Code for the article *A fuzzy-Bayesian beneficial outcome pathway for resveratrol in allergic
and viral airway inflammation: probabilistic network synthesis of in vitro, ex vivo and in vivo
evidence* (Perri A, Pandolfo A, Carlino G, Lazzara V, Bonomolo A, Gagliardo R, Malizia V, La Grutta S).

## Why a network instead of a forest plot

The review includes 67 preclinical and clinical studies (85 read in full text) with 1,388
contrasts on dozens of endpoints, from cytokines and cell counts to airway hyper-responsiveness
and viral titres. A standard meta-analysis needs one endpoint per pool and would throw most of
this away. The model works like this:

1. Each contrast becomes a reversal fraction (the share of the stimulus-induced change that
   resveratrol undoes), fuzzy-encoded into benefit classes.
2. Contrasts are assigned to the nodes of a beneficial outcome pathway (SIRT1/AMPK, redox,
   NF-κB, Th2 cytokines, IgE, mast cells, viral replication, …).
3. Nodes and key-event relationships get Dirichlet posteriors from the experimental arms,
   weighted by context (disease model, timing, dose band). SYRCLE risk of bias is used in the
   sensitivity analyses.
4. The network can then be queried, e.g. P(at least moderate benefit on airway hyper-responsiveness
   | allergic, preventive, mid dose), with uncertainty from posterior sampling.
5. Validation: each study is left out in turn and predicted from the others. A Hedges' g
   meta-analysis is the cross-check; dose translation, refits by metric and within-study
   dose-response come after.

## Files

| File | Purpose |
|---|---|
| `analysis.py` | Harmonisation, fuzzy encoding, network fitting, queries, LOSO validation, Hedges' g, dose translation, sensitivity analyses |
| `robustness.py` | Metric agreement, metric-specific refits, within-study dose contrasts, clinical trials by formulation, route of administration |
| `extra2.py` | SYRCLE-based sensitivity analyses, additional exclusions, Egger tests, Figure S7 |
| `figures.py`, `fig_s1_flow.py`, `fig_s6.py` | Figures |
| `run_all.py` | Runs the pipeline in order (about 20 s on a laptop) |
| `verify_manuscript.py` | Checks 113 values reported in the article against the outputs |
| `DATA_DICTIONARY.md` | Every column and controlled vocabulary of the dataset |

## Data and run

The dataset (`data/studies.csv`, `data/outcomes.csv`, `data/syrcle/`, `data/supporting/`) is in
the Zenodo deposit that accompanies the article (data CC BY 4.0). Copy it into `data/`, then:

```bash
pip install -r requirements.txt
python run_all.py
python verify_manuscript.py   # expected: 113 of 113 checks passed
```

Two reviewers extracted the data with help from a vision-language model run locally, which also
read values shown only in figures. Two more reviewers checked every study against the source, and
an independent audit re-extracted a stratified random sample without seeing the stored values.
