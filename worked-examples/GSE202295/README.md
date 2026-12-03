# Muscle gene expression just after cycling

[GSE202295](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202295) · Claude Sonnet 5.5 · 20 matched pairs · December 1, 2026 workflow

**The primary edgeR analysis found 245 genes at 5% FDR immediately after cycling. Of these, 174 stayed below that threshold when any one pair was left out.**

How did skeletal muscle expression change immediately after cycling in the same men with type 2 diabetes?

## Results

The primary edgeR (`4.10.1`) fit returned adjusted p-values for all 26,872 modeled genes.

![Volcano plot of follow-up versus baseline. The gene labels mark up to four discoveries per direction.](figures/volcano.png)

| Method | Adjusted p-values | Genes at 5% FDR |
| --- | ---: | ---: |
| DESeq2 | 19,578 | 251 |
| edgeR | 26,872 | 245 |
| limma-voom | 26,872 | 207 |

Across all three methods, 195 genes met 5% FDR with the same direction. The analysis estimates immediate change in the type 2 diabetes group. Comparing responses between diabetes and normal glucose tolerance would require a group-by-time analysis. [Original study](https://doi.org/10.1126/sciadv.abo3192)

## Sample selection and QC

Library IDs in the authors’ count headers were matched to the GEO sample titles. The join covered all 111 count columns. The question used only the 20 complete baseline and immediate post-exercise pairs in the type 2 diabetes group. One participant in that group had no immediate post-exercise sample.

Automated December 1 count QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`) clears **0 of 20 pairs flagged**: library totals span `15.9M` to `30.5M` counts (`18,675` to `23,505` detected genes), nuclear cytoplasmic rRNA is `0.00%` across all 40 libraries (polyadenylated mitochondrial rRNA `MT-RNR1`/`MT-RNR2` spans `34.6%` to `73.8%`, as expected in mitochondrion-rich human skeletal muscle, reported separately as `mt_rrna_pct`), `XIST` vs. Y-chromosome checks confirm `20/20` male concordance, and median top-500 pair correlation is `0.38` with zero reversed pairs. All 20 pair connectors are drawn on both the QC sheet and PCA. Raw-read quality remains outside the count matrix.

![Neutral 4-panel QC verification sheet for GSE202295](figures/qc-sheet.png)

![PCA of the included samples with all 20 pair links drawn. Blue circles represent baseline. Orange triangles represent follow-up.](figures/pca.png)

## Sources and downloads

[Study paper](https://pubmed.ncbi.nlm.nih.gov/36070371/)

[Samples and inputs](data/README.md) · [Full results](tables/results.tsv.gz) · [Expression matrix](data/author-counts.tsv.gz) · [Sample QC](tables/sample-qc.tsv) · [Pair QC](tables/pair-qc.tsv) · [PCA values](tables/pca.tsv) · [Results by method](tables/method-results.tsv.gz) · [Pair omission results](tables/pair-sensitivity.tsv.gz) · [Run record](run-record.json) · [Evaluation](evaluation.md)

[Download HTML report](worked-example.html?raw=1) · [Quarto source](worked-example.qmd)
