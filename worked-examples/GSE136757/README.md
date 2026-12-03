# Psoriasis lesion response measured by microarray

[GSE136757](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136757) · GPT-6.2 Sol · 5 matched pairs · December 1, 2026 workflow

**In five biopsy pairs, 631 probe sets met 5% FDR for change in psoriatic lesional skin between baseline and week 4.**

How did lesional skin expression change within patients receiving the 100 mg dose of PF-06700841?

## Results

The paired limma (`3.68.4`) fit modeled 54,675 probe sets. Of 54,675 with adjusted p-values, 631 met 5% FDR.

![Volcano plot of follow-up versus baseline. The probe-set IDs mark up to four discoveries per direction.](figures/volcano.png)

[Full results](tables/results.tsv.gz)

Probe sets are the unit of testing and multiple probes can target the same gene. This within-arm result does not estimate a placebo-adjusted treatment effect.

## Sample selection and QC

The deposited GPL570 table contains log-scale probe intensities after GCRMA and batch adjustment. Each of the five pairs shared a recorded processing batch. The paired limma analysis modeled the five follow-up minus baseline differences with empirical Bayes moderation.

Automated December 1 microarray QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`) clears **0 of 5 pairs flagged**: sample medians span `3.78` to `3.89` (IQR `6.00` to `6.07`) with zero array-scale outliers, all five pairs move left to right along PC1 (`51.2%` variance, median top-500 pair correlation `0.80`), and Affymetrix HG-U133 Plus 2.0 sex-marker probes (`XIST` vs. `RPS4Y1`/`DDX3Y`/`KDM5D`) confirm `5/5` male concordance. Raw array CEL images and RNA quality were outside this matrix-level review.

![Neutral 4-panel QC verification sheet for GSE136757](figures/qc-sheet.png)

![PCA of the included samples. Blue circles represent baseline. Orange triangles represent follow-up.](figures/pca.png)

## Sources and downloads

[Study paper](https://pubmed.ncbi.nlm.nih.gov/31972249/)

[Samples and inputs](data/README.md) · [Expression matrix](data/GSE136757_series_matrix.txt.gz) · [Sample QC](tables/sample-qc.tsv) · [Pair QC](tables/pair-qc.tsv) · [PCA values](tables/pca.tsv) · [Run record](run-record.json) · [Evaluation](evaluation.md)

[Download HTML report](worked-example.html?raw=1) · [Quarto source](worked-example.qmd)
