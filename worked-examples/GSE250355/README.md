# Bone lesion gene expression after denosumab

[GSE250355](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250355) · Claude Opus 5.5 · 6 matched pairs · December 1, 2026 workflow

**In six fibrous dysplasia biopsy pairs, 585 genes met 5% FDR in all three methods with the same direction.**

How did expression in fibrous dysplasia bone lesions change from before to after denosumab?

## Results

DESeq2 (`1.52.0`, `alpha = 0.05`) modeled 27,604 genes. Of 20,111 with adjusted p-values, 1,556 met 5% FDR. edgeR (`4.10.1`) called 803 genes and limma-voom (`3.68.4`) called 849. The DESeq2 refits after omitting one pair at a time called between 695 and 2,148 genes. Of the original 1,556 DESeq2 discoveries, 483 met 5% FDR in every refit.

![Volcano plot of follow-up versus baseline. The gene labels mark up to four discoveries per direction.](figures/volcano.png)

[Full results](tables/results.tsv.gz)

SOST and BGLAP increased in all three methods, as the authors reported for this cohort in Supplementary Figure 5c,d. The study’s histology provides a separate measure of bone maturation. The RNA comparison estimates paired change during treatment, which can reflect shifts in cell composition or expression within cells. [Method comparison](tables/method-results.tsv.gz) · [Original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10879491/)

## Sample selection and QC

Six of the eight trial participants had biopsies at baseline and six months. The paired fit used all 12 available count libraries.

Automated December 1 count QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`) clears **0 of 6 pairs flagged**: library totals span `27.2M` to `46.1M` counts (`16,338` to `26,018` detected genes), nuclear rRNA is `4.06%` to `21.71%`, all 6 pairs move in the same direction along PC1 (`62.1%` variance, median top-500 pair correlation `0.57`, with pairs `DB08`, `DB04`, and `DB09` showing the largest shifts), and `XIST` vs. Y-chromosome checks confirm `6/6` female concordance. Raw-read quality remains outside the count matrix.

![Neutral 4-panel QC verification sheet for GSE250355](figures/qc-sheet.png)

![PCA of the included samples. Blue circles represent baseline. Orange triangles represent follow-up.](figures/pca.png)

## Sources and downloads

[Study paper](https://www.nature.com/articles/s41413-023-00311-7)

[Samples and inputs](data/README.md) · [Expression matrix](data/counts.tsv.gz) · [Sample QC](tables/sample-qc.tsv) · [Pair QC](tables/pair-qc.tsv) · [PCA values](tables/pca.tsv) · [Results by method](tables/method-results.tsv.gz) · [Pair omission results](tables/pair-sensitivity.tsv.gz) · [Run record](run-record.json) · [Evaluation](evaluation.md)

[Download HTML report](worked-example.html?raw=1) · [Quarto source](worked-example.qmd)
