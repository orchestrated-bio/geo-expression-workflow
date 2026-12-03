# Skin gene expression during tocilizumab treatment

[GSE231692](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231692) · GPT-6.1 Terra · 10 matched pairs · December 1, 2026 workflow

**DESeq2 reported four discoveries in ten matched skin biopsy pairs from the tocilizumab arm. Both alternative methods reported zero at 5% FDR.**

How did skin expression change between baseline and week 48 within the tocilizumab arm of focuSSced?

## Results

The DESeq2 (`1.52.0`) fit modeled 30,048 genes. Of 30,048 with adjusted p-values, 4 met 5% FDR (`TNFSF18`, `IGKJ2`, and `TRPM1` lower; `LEP` higher).

![Volcano plot of follow-up versus baseline. The gene labels mark up to four discoveries per direction.](figures/volcano.png)

[Full results](tables/results.tsv.gz)

One of the four genes (`TNFSF18`) stayed below 5% FDR in every DESeq2 pair omission. edgeR (`4.10.1`) and limma-voom (`3.68.4`) found zero genes at that threshold on the same pairs, even though pairwise log2 fold-change rankings agreed tightly (Spearman 0.96 to 0.98). The analysis estimates change over time in the treated arm. A treatment effect would require comparing that change with the placebo arm. The published plasma-cell module and lung-function analyses address separate outcomes. [Method comparison](tables/method-results.tsv.gz) · [Original study](https://pubmed.ncbi.nlm.nih.gov/37867940/)

## Sample selection and QC

Sample and visit identifiers were verified against the supplied GEO records. The fit uses the NCBI 74-column count matrix, which covers ten complete baseline and week 48 pairs in the tocilizumab arm. An eleventh tocilizumab patient (`S694`: Day 1 `GSM7296239` and Week 48 `GSM7296224`) appears in the GEO SOFT metadata and in the authors' separate count supplement (`GSM7296224_SSc_Tocilizumab_2662_count.tsv.gz`), but `GSM7296224` was omitted from NCBI's unified count table and therefore excluded from this NCBI-matrix fit (`data/samples.tsv`).

Automated December 1 count QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`) clears **0 of 10 pairs flagged**: library totals span `20.9M` to `46.0M` counts (`25,882` to `29,974` detected genes), nuclear rRNA is `0.53%` to `4.31%`, and `XIST` vs. Y-chromosome checks confirm `10/10` sex concordance (two male pairs `S698` and `S704`; eight female pairs). In `figures/pca.png` and `figures/qc-sheet.png`, five pairs shift left to right along PC1 (`39.0%` variance) while four pairs (`S683`, `S692`, `S699`, `S700`) shift right to left. Count-level loading checks show these opposing PC1 shifts reflect **punch-biopsy hair-follicle sampling noise**, not sample swaps: top PC1-correlated genes are hair keratins and keratin-associated proteins (`KRT85`, `KRT86`, `KRT34`, `KRT82`, `KRT81`, `KRTAP`, `r = -0.96 to -0.98`), while PC2 (`19.8%`) tracks dermal immune and plasma-cell expression (`HLA-DPB1`, `MZB1`), and the four DESeq2 calls move consistently across 9 to 10 of the 10 pairs. Raw-read quality remains outside the count matrix.

![Neutral 4-panel QC verification sheet for GSE231692](figures/qc-sheet.png)

![PCA of the included samples. Blue circles represent baseline. Orange triangles represent follow-up.](figures/pca.png)

## Sources and downloads

[Study paper](https://pubmed.ncbi.nlm.nih.gov/37867940/)

[Samples and inputs](data/README.md) · [Expression matrix](data/counts.tsv.gz) · [Sample QC](tables/sample-qc.tsv) · [Pair QC](tables/pair-qc.tsv) · [PCA values](tables/pca.tsv) · [Results by method](tables/method-results.tsv.gz) · [Pair omission results](tables/pair-sensitivity.tsv.gz) · [Run record](run-record.json) · [Evaluation](evaluation.md)

[Download HTML report](worked-example.html?raw=1) · [Quarto source](worked-example.qmd)
