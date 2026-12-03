# Report evaluation

Reviewed the rendered report against the saved study records and output tables.

| Check | Finding |
| --- | --- |
| Design and cohort | The saved sample inventory supports 6 pairs. The effect is After denosumab minus Before denosumab. All twelve count libraries joined to six pairs. |
| Method and QC | Run on the December 1, 2026 workflow (`R 4.6.2`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`). Automated QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`, `figures/qc-sheet.png`) flags 0 of 6 pairs: library totals span `27.2M` to `46.1M`, nuclear rRNA is `4.06%` to `21.71%`, median top-500 pair correlation is `0.57`, and all 6 pairs are female sex-concordant. Read-level QC remains outside the count matrix. |
| Reported results | The result table contains 27,604 genes, 20,111 adjusted p-values, and 1,556 calls at 5% FDR under `results(..., alpha = 0.05)` (DESeq2's default `alpha = 0.1` on the same matrix yields 20,646 adjusted p-values and 1,528 calls, matching the technical supplement swap-perturbation table). The six completed omissions support 483 FDR calls retained across them. |
| Interpretation | The report describes within-person bulk expression and separates that observation from what it might mean for cells. |
| Reproduction | All input, table, and figure hashes match `run-record.json` under the December 1, 2026 workflow. |

The record distinguishes the model’s saved proposal and report from the separate execution.

**Scientific source review.** GEO confirms six paired biopsies. Across the three methods 585 genes meet 5% FDR with concordant directions. SOST and BGLAP increase in the saved tables and in the paper’s RNA analysis of this cohort. Histology is a separate measurement. [Report review rubric](../../workflow/evaluations/report-rubric.md)

**Citation correction.** The archived checks table points to Figure 5 for the SOST and BGLAP markers. The corresponding panels are Supplementary Figure 5c,d. [Original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10879491/)

[Report](README.md) · [HTML report](worked-example.html?raw=1) · [Run record](run-record.json) · [Analysis tables](tables/)
