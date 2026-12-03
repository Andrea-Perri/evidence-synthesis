# Galectin-10 in nasal inflammation of children with allergic rhinitis

Statistical analysis for Manna OM, Malizia V, Perri A, La Grutta S, Fucarino A, Picone D,
Profita M, Bucchieri F, Rappa F, Gagliardo R. *Crystalline Insights into Nasal Mucosa
Inflammation and Remodeling: Unveiling Role of Galectin-10*. Biomolecules 2026;16(1):77.
doi:[10.3390/biom16010077](https://doi.org/10.3390/biom16010077) (cover article of the issue).

Galectin-10 (Gal-10) forms Charcot-Leyden crystals and is a marker of eosinophilic
inflammation. The question was whether nasal Gal-10 and IL-5 identify subgroups of children
with seasonal allergic rhinitis, and which markers separate those subgroups.

`galectin10_clusters.R`:

1. A one-class SVM (linear kernel, ν = 0.085) on standardised Gal-10 and IL-5 splits the
   children into those inside the support boundary and those outside it.
2. Missing values are imputed with missForest; Gal-10 is then correlated with total IgE, IFN-γ,
   blood eosinophils, nasal FeNO and IL-5.
3. Boxplots of Gal-10, IL-5 and MUC5AC by cluster (the figure in the article).
4. Fisher's discriminant ratio (between-cluster over within-cluster variance) for every measured
   variable, to see which markers tell the clusters apart.

Input: `data/Dati_completi_ok.csv`, with one row per child (not distributed).
Requires R (≥ 4.2):

```r
install.packages(c("e1071", "dplyr", "ggplot2", "gridExtra", "missForest"))
```

Run from this folder: `Rscript galectin10_clusters.R`
