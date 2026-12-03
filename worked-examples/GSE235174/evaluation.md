# Report evaluation

Reviewed the rendered report against the saved study records and output tables.

| Check | Finding |
| --- | --- |
| Design and cohort | The saved sample inventory supports 4 pairs. The effect is After rehabilitation minus Before rehabilitation. Both cohort fits used the authors’ matrix. |
| Method and QC | Run on the December 1, 2026 workflow (`R 4.6.2`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`). Automated QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`, `figures/qc-sheet.png`) flags 0 of 4 pairs: library totals span `11.5M` to `21.3M`, nuclear rRNA is `0.00%` (mRNA-only matrix), and Panel D falls back cleanly to within-pair top-500 correlation bars (`median -0.11`) because `XIST` lncRNA is absent from the mRNA columns. Read-level QC remains outside the count matrix. |
| Reported results | The result table contains 14,603 genes, 14,603 adjusted p-values, and 0 calls at 5% FDR. The pair addition summary on the authors' count matrix gives 13 DESeq2 calls with three pairs and zero with four (by comparison, the 3-pair fit on NCBI's 7-column count matrix reported in the technical supplement gives 11 DESeq2 and 13 edgeR calls). All three full-cohort methods yielded zero. Nineteen Excel date-converted gene symbols (`3-Mar` through `12-Sep`) inherited verbatim from the authors' count file remain untouched in the saved tables after dropping two duplicate date collisions (`1-Mar`, `2-Mar`). |
| Interpretation | The report describes a four-person pilot and limits the null result to the tested cohort and methods. |
| Reproduction | All input, table, and figure hashes match `run-record.json` under the December 1, 2026 workflow. |

The record identifies the model-led workflow run.

**Scientific source review.** The public sample titles and author count headers support all four pairs. The original study sampled participants who benefited from rehabilitation. Zero calls at 5% FDR applies to this cohort and threshold. [Report review rubric](../../workflow/evaluations/report-rubric.md)

[Report](README.md) · [HTML report](worked-example.html?raw=1) · [Run record](run-record.json) · [Analysis tables](tables/)
