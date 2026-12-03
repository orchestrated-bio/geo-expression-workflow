# Report evaluation

Reviewed the rendered report against the saved study records and output tables.

| Check | Finding |
| --- | --- |
| Design and cohort | The saved sample inventory supports 21 pairs. The effect is Day 1 minus Day 0. The sample table confirms five records without a count column and three without an eligible mate. |
| Method and QC | Run on the December 1, 2026 workflow (`R 4.6.2`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`). Automated QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`, `figures/qc-sheet.png`) flags 5 of 21 pairs: 4 `high_rrna` ribo-depletion failures (`units 2, 14, 15, 17` at `85.5%` to `90.6%` nuclear rRNA, driving the `62.6%`-variance PC1 split) and 1 `shallow_library` (`unit 4`, `GSM8129085` at `1.80M` counts, `6.36x` shallower than Day 0). All 21 pairs are sex-concordant (`11` female, `10` male; zero cross-sex swaps), and all 21 pair links are drawn on `figures/pca.png`. |
| Reported results | The result table contains 27,434 genes, 15,201 adjusted p-values, and 417 calls at 5% FDR (including `MT-RNR1` at `padj = 0.0056`). The 21 completed omissions support 207 FDR calls retained across them. |
| Interpretation | The report confines the result to the observed day-one expression response and highlights the automated rRNA and shallow-library QC flags. |
| Reproduction | All input, table, and figure hashes match `run-record.json` under the December 1, 2026 workflow. |

The record distinguishes the model’s saved proposal and report from the separate execution.

**Scientific source review.** GEO gives 25 before-and-after sets and count availability leaves 21 complete pairs. The three methods agree in direction and 5% FDR on 316 genes (`run-record.json` `common_hits = 285` reflects BH re-adjustment across all 27,434 shared tests rather than each method's native FDR). Automated count QC confirms why visual PCA inspection paired with nuclear rRNA and depth gates is essential: the 4 ribo-depletion-failed pairs dominate PC1 (`62.6%` variance) and leave only `1.72M` to `2.58M` non-nuclear-rRNA reads per library. [Report review rubric](../../workflow/evaluations/report-rubric.md)

[Report](README.md) · [HTML report](worked-example.html?raw=1) · [Run record](run-record.json) · [Analysis tables](tables/)
