# Report evaluation

Reviewed the rendered report against the saved study records and output tables.

| Check | Finding |
| --- | --- |
| Design and cohort | The saved sample inventory supports 20 pairs. The effect is Post-exercise minus Baseline. The saved library crosswalk covered 111 columns. Twenty pairs were eligible for this contrast. |
| Method and QC | Run on the December 1, 2026 workflow (`R 4.6.2`, `edgeR 4.10.1`, `DESeq2 1.52.0`, `limma 3.68.4`). Automated QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`, `figures/qc-sheet.png`) flags 0 of 20 pairs: library totals span `15.9M` to `30.5M`, nuclear cytoplasmic rRNA is `0.00%` (expected skeletal-muscle `MT-RNR1`/`MT-RNR2` spans `34.6%` to `73.8%`, tracked separately in `mt_rrna_pct`), all 20 pairs are male sex-concordant, and all 20 pair connectors appear on `figures/pca.png`. Read-level QC remains outside the count matrix. |
| Reported results | The result table contains 26,872 genes, 26,872 adjusted p-values, and 245 calls at 5% FDR. The three method counts (`251` DESeq2, `245` edgeR, `207` limma-voom; `195` unanimous) agree with their tables. The saved refit record shows 20 completed omissions and 174 edgeR calls retained across them. |
| Interpretation | The report confines the result to the immediate within-group response. |
| Reproduction | All input, table, and figure hashes match `run-record.json` under the December 1, 2026 workflow. |

The record identifies the model-led workflow run.

**Scientific source review.** The original GEO metadata match library IDs and confirm 20 eligible immediate-post pairs. The three methods have 195 discoveries with a shared effect direction. This fit compares timepoints within men with type 2 diabetes. [Report review rubric](../../workflow/evaluations/report-rubric.md)

[Report](README.md) · [HTML report](worked-example.html?raw=1) · [Run record](run-record.json) · [Analysis tables](tables/)
