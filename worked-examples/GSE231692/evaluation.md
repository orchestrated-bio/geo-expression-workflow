# Report evaluation

Reviewed the rendered report against the saved study records and output tables.

| Check | Finding |
| --- | --- |
| Design and cohort | The saved NCBI-matrix sample inventory supports 10 pairs (`Week 48 minus Day 1 baseline`). An eleventh tocilizumab pair (`S694`) was omitted from NCBI's unified count matrix (`GSM7296224` absent, present in GEO's author supplement) and is explicitly noted in `README.md`. |
| Method and QC | Run on the December 1, 2026 workflow (`R 4.6.2`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`). Automated QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`, `figures/qc-sheet.png`) flags 0 of 10 pairs: library totals span `20.9M` to `46.0M`, nuclear rRNA is `0.53%` to `4.31%`, all 10 pairs are sex-concordant (`2` male, `8` female), and opposing PC1 (`39.0%`) swings (`S683`, `S692`, `S699`, `S700`) reflect punch-biopsy hair-follicle keratin variation (`KRT85`/`KRT86`/`KRTAP`, `r = -0.97`), not sample swaps. Read-level QC remains outside the count matrix. |
| Reported results | The result table contains 30,048 genes, 30,048 adjusted p-values, and 4 calls at 5% FDR. The primary table and ten completed omissions support the report’s four full-fit calls and one stable FDR call (`TNFSF18`). |
| Interpretation | The report limits the result to change over time in the treated arm. |
| Reproduction | All input, table, and figure hashes match `run-record.json` under the December 1, 2026 workflow. |

The record distinguishes the model’s saved proposal and report from the separate execution.

**Scientific source review.** GEO confirms paired visits in ten treated patients in the NCBI count table (plus `S694` in the author supplement). edgeR and limma-voom have zero discoveries at 5% FDR. A treatment effect and the published lung-function or plasma-cell module findings require different comparisons. [Report review rubric](../../workflow/evaluations/report-rubric.md)

[Report](README.md) · [HTML report](worked-example.html?raw=1) · [Run record](run-record.json) · [Analysis tables](tables/)
