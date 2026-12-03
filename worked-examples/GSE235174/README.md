# Blood gene expression after COPD rehabilitation

[GSE235174](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235174) · GPT-6 Luna · 4 matched pairs · December 1, 2026 workflow

**The authors’ count file recovered a fourth pair. With all four pairs included, no gene met 5% false discovery rate (FDR) in any of the three methods.**

How did blood leukocyte expression change after 12 weeks of pulmonary rehabilitation in the same people with COPD?

## Results

All three methods (`DESeq2 1.52.0`, `edgeR 4.10.1`, `limma-voom 3.68.4`) tested the same 14,603 genes.

| Method | Adjusted p-values | Genes at 5% FDR |
| --- | ---: | ---: |
| DESeq2 | 14,603 | 0 |
| edgeR | 14,603 | 0 |
| limma-voom | 14,603 | 0 |

All 13 genes called by DESeq2 in the three-pair fit kept the same direction with four pairs. None met 5% FDR after the fourth pair was included. The published study sampled four participants who benefited from rehabilitation. Small or variable changes could be missed in this cohort. [Three-pair and four-pair results](tables/pair-addition.tsv) · [Original study](https://doi.org/10.1186/s12931-023-02461-y)

## Sample selection and QC

The NCBI-generated matrix contained seven libraries. The authors’ integer mRNA counts contained all eight. The analysis used the author matrix for both the three-pair and four-pair comparisons, omitting two unresolved duplicate Excel-mangled gene rows (`1-Mar` and `2-Mar`).

Automated December 1 count QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`) clears **0 of 4 pairs flagged**: library totals span `11.5M` to `21.3M` counts (`14,673` to `15,202` detected genes) and nuclear rRNA is `0.00%` (mRNA-only author table). Because the authors' mRNA count columns exclude lncRNAs (`XIST`), sex-marker inference is marked indeterminate and Panel D of the QC sheet displays within-pair top-500 gene correlation bars instead (`median -0.11`, consistent with a null 4-pair pilot). Raw-read quality remains outside the count matrix.

![Neutral 4-panel QC verification sheet for GSE235174](figures/qc-sheet.png)

![PCA of the included samples. Blue circles represent baseline. Orange triangles represent follow-up.](figures/pca.png)

## Sources and downloads

[Study paper](https://pubmed.ncbi.nlm.nih.gov/37312153/)

[Samples and inputs](data/README.md) · [Full results](tables/results.tsv.gz) · [Expression matrix](data/author-counts.tsv.gz) · [Sample QC](tables/sample-qc.tsv) · [Pair QC](tables/pair-qc.tsv) · [PCA values](tables/pca.tsv) · [Results by method](tables/method-results.tsv.gz) · [Three-pair and four-pair results](tables/pair-addition.tsv) · [Run record](run-record.json) · [Evaluation](evaluation.md)

[Download HTML report](worked-example.html?raw=1) · [Quarto source](worked-example.qmd)
