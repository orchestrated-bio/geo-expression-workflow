# Report evaluation

Reviewed the rendered report against the saved study records and output tables.

| Check | Finding |
| --- | --- |
| Design and cohort | The saved sample inventory supports 5 pairs. The effect is Week 4 minus Baseline. The signs in the result table agree with follow-up minus baseline from the deposited intensities. |
| Method and QC | Run on the December 1, 2026 workflow (`R 4.6.2`, `limma 3.68.4`) on deposited GCRMA-normalized log intensities. Automated QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`, `figures/qc-sheet.png`) flags 0 of 5 pairs: medians span `3.78` to `3.89` (IQR `6.00` to `6.07`), all five pairs move consistently along PC1 (`51.2%` variance, median top-500 pair correlation `0.80`), and Affymetrix `XIST` vs. Y-chromosome probes confirm `5/5` male concordance. Raw array image QC remains outside the matrix. |
| Reported results | The result table contains 54,675 probe sets, 54,675 adjusted p-values, and 631 calls at 5% FDR. The five-pair comparison yields probe-set estimates. |
| Interpretation | The report describes probe sets and limits inference to the treated arm. |
| Reproduction | All input, table, and figure hashes match `run-record.json` under the December 1, 2026 workflow. |

The record distinguishes the model’s saved proposal and report from the separate execution.

**Scientific source review.** The public matrix confirms the subject, tissue and timepoint joins and the shared processing batch within each pair. The 631 calls are probe-set discoveries in one arm. A placebo-adjusted estimate would need the comparison arm. [Report review rubric](../../workflow/evaluations/report-rubric.md)

[Report](README.md) · [HTML report](worked-example.html?raw=1) · [Run record](run-record.json) · [Analysis tables](tables/)
