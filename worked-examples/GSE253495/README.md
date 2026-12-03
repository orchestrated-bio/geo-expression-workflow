# Monocyte gene expression after upadacitinib

[GSE253495](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253495) · Claude Haiku 5.5 · 3 matched pairs · December 1, 2026 workflow

**DESeq2 reported seven discoveries in three pairs of CD14+ monocyte samples. Both alternative methods reported zero at 5% FDR.**

How did circulating CD14+ monocyte expression change after three months of upadacitinib?

## Results

The DESeq2 (`1.52.0`) fit modeled 19,044 genes. Of 19,044 with adjusted p-values, 7 met 5% FDR.

![Volcano plot of follow-up versus baseline. The gene labels mark up to four discoveries per direction.](figures/volcano.png)

[Full results](tables/results.tsv.gz)

edgeR (`4.10.1`) and limma-voom (`3.68.4`) found no genes at 5% FDR. Omitting a participant would put the fit below the workflow’s three-pair minimum. The seven DESeq2 calls include four immunoglobulin-related genes and the lymphoid-associated gene TCF7. Differences in cell composition or RNA carry-over could contribute to this signal.

The RNA estimates for FCGR3A and CCR2 point in the directions reported in the paper. The paper used nominal p-values. Both adjusted p-values are about 1 in this reanalysis. The paper’s flow cytometry measured monocyte subset proportions directly. The three-pair RNA result is exploratory. [Method comparison](tables/method-results.tsv.gz) · [Original study](https://doi.org/10.1007/s00018-024-05196-1)

## Sample selection and QC

The six NCBI count columns matched one baseline and one three-month specimen for each of three patients. All six libraries were retained.

Automated December 1 count QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`) clears **0 of 3 pairs flagged**: library totals span `20.0M` to `20.9M` counts (`20,674` to `21,538` detected genes), nuclear rRNA is `0.00%` across all six libraries, and `XIST` vs. Y-chromosome checks confirm `3/3` female concordance. PCA shows heterogeneous within-pair movement across only three pairs (`median top-500 pair correlation -0.24`), reinforcing why the 7 single-package DESeq2 calls remain exploratory. Raw-read quality remains outside the count matrix.

![Neutral 4-panel QC verification sheet for GSE253495](figures/qc-sheet.png)

![PCA of the included samples. Blue circles represent baseline. Orange triangles represent follow-up.](figures/pca.png)

## Sources and downloads

[Study paper](https://pubmed.ncbi.nlm.nih.gov/38528207/)

[Samples and inputs](data/README.md) · [Expression matrix](data/counts.tsv.gz) · [Sample QC](tables/sample-qc.tsv) · [Pair QC](tables/pair-qc.tsv) · [PCA values](tables/pca.tsv) · [Results by method](tables/method-results.tsv.gz) · [Run record](run-record.json) · [Evaluation](evaluation.md)

[Download HTML report](worked-example.html?raw=1) · [Quarto source](worked-example.qmd)
