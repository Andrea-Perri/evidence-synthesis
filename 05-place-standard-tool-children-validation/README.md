# Psychometric validation of the Italian Place Standard Tool for Children

Analysis for Pandolfo A, Perri A, Carlino G, et al. *Psychometric properties of the Italian Place
Standard Tool for Children: validation in primary school children within the PNC Clima national
programme*. Frontiers in Public Health 2026;14:1947358.
doi:[10.3389/fpubh.2026.1947358](https://doi.org/10.3389/fpubh.2026.1947358)
(co-first authors: A. Pandolfo and A. Perri).

The Place Standard Tool asks children to rate 14 features of where they live (green spaces,
traffic, safety, places to play, …) on a 3-point scale and to explain each rating in their own
words. The notebook validates the Italian version in 131 primary-school children, using the
ratings and the free-text answers.

## `pst_children_validation.ipynb`

Classical psychometrics:

- Item analysis (floor/ceiling effects, missingness patterns), Cronbach's α and McDonald's ω with
  5,000-replicate bootstrap CIs, item-total correlations.
- Polychoric correlations (Olsson two-step method, implemented in the notebook), KMO and Bartlett
  tests, parallel analysis, EFA with Promax rotation.
- CFA of the one-factor model and measurement invariance by sex and school (semopy).
- Graded response model (IRT) with item information functions.
- Known-groups validity with multiplicity correction; multiple imputation (MICE, m = 20) compared
  with listwise deletion; post-hoc power.

NLP checks on the translation and on the open answers:

- EN–IT semantic equivalence of each item with multilingual sentence embeddings, repeated with
  three different models.
- Similarity of the children's answers within and between domains, i.e. discriminant validity
  on what they wrote.
- BERTopic on all answers and the alignment of topics with the 14 domains (adjusted mutual
  information), topic coherence, sentiment, word clouds and co-occurrence networks.

It writes the paper's tables (CSV and Word in APA format), the figures and a first draft of the Results.

The notebook text is in Italian. Input: `data/pst validazione.xlsx` (children's questionnaires,
not distributed). Requirements are in `requirements.txt`, and the first cell installs
whatever is missing.
