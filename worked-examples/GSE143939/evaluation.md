# Report evaluation

Reviewed against the saved analysis tables, run record, and the study paper.

| Check | Finding |
| --- | --- |
| Cohort and contrast | The sample table contains 12 specimens. Ten form five complete tumor and adjacent tissue pairs in the count matrix. The report gives the tumor-minus-adjacent direction. |
| Method and QC | Run on the December 1, 2026 workflow (`R 4.6.2`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`) on NCBI integer counts. Automated QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`, `figures/qc-sheet.png`) flags 0 of 5 pairs: library totals span `16.6M` to `26.0M`, nuclear rRNA is `12.5%` to `36.6%` (typical ribo-depleted total-RNA/circRNA library with `11.5M` to `18.8M` usable non-rRNA reads per sample), median top-500 pair correlation is `0.83`, and all 5 pairs are sex-concordant (`2` female, `3` male). Raw-read quality remains outside the count matrix. |
| Reported results | The gene table has 30,400 modeled genes, 28,042 adjusted p-values, and 8,376 calls at 5% FDR under `results(..., alpha = 0.05)` (using DESeq2's default `alpha = 0.1` on the same matrix yields 28,631 adjusted p-values and 8,340 calls, matching the technical supplement swap-perturbation table). The four genes named in the volcano caption have the stated directions. The headline pathway directions and FDR calls agree with the full fit and five pair omissions. |
| Interpretation | The report treats the enrichment as exploratory and describes cell composition as a possible explanation. The contrast is between paired specimens. |
| Reproduction | All input, table, and figure hashes match `run-record.json` under the December 1, 2026 workflow. |

This example uses the reference fit rather than a model-specific run. [Report](README.md) · [HTML report](worked-example.html?raw=1) · [Run record](run-record.json) · [Sample QC](tables/sample-qc.tsv) · [Pair QC](tables/pair-qc.tsv) · [Gene results](tables/results.tsv.gz) · [Pathway results](tables/hallmark-results.tsv)

**Scientific source review.** The paper describes six tumor and adjacent-tissue pairs. Five were represented in the count matrix. The saved tissue expression results support exploratory pathway differences. The paper’s circ1662 experiments and metastasis findings use other measurements. [Report review rubric](../../workflow/evaluations/report-rubric.md)
