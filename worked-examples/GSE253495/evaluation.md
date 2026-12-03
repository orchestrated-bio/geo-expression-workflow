# Report evaluation

Reviewed the rendered report against the saved study records and output tables.

| Check | Finding |
| --- | --- |
| Design and cohort | The saved sample inventory supports 3 pairs. The effect is After 3 months minus Before upadacitinib. The archive shows all six libraries retained. |
| Method and QC | Run on the December 1, 2026 workflow (`R 4.6.2`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`). Automated QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`, `figures/qc-sheet.png`) flags 0 of 3 pairs: library totals span `20.0M` to `20.9M`, nuclear rRNA is `0.00%`, and all 3 pairs are female sex-concordant. Read-level QC remains outside the count matrix. |
| Reported results | The result table contains 19,044 genes, 19,044 adjusted p-values, and 7 calls at 5% FDR. The paired sensitivity check was unavailable at three pairs. |
| Interpretation | The report treats the result as exploratory and explains the sample-size limit. |
| Reproduction | All input, table, and figure hashes match `run-record.json` under the December 1, 2026 workflow. |

The record distinguishes the model’s saved proposal and report from the separate execution.

**Scientific source review.** GEO confirms three monocyte sample pairs. The seven DESeq2 discoveries do not appear at 5% FDR with edgeR or limma-voom. The paper’s measurements of monocyte subset proportions used flow cytometry. [Report review rubric](../../workflow/evaluations/report-rubric.md)

The DESeq2 discoveries include IGHA1, IGHA2, IGKC, JCHAIN and TCF7. Cell composition or RNA carry-over are plausible explanations. [Feature results](tables/results.tsv.gz) · [PCA values](tables/pca.tsv)

[Report](README.md) · [HTML report](worked-example.html?raw=1) · [Run record](run-record.json) · [Analysis tables](tables/)
