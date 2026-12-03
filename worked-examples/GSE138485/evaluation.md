# Report evaluation

Reviewed against the saved analysis tables, run summary, analysis script, and the published study (*Genome Medicine* 2020, PMID 33225985).

| Check | Finding |
| --- | --- |
| Design and cohort | GEO records confirm 64 libraries forming 32 matched HBV-HCC tumor and adjacent non-tumor liver pairs (29 male, 3 female). Effect direction is HCC tumor minus adjacent liver. |
| Method and QC | Run on the December 1, 2026 workflow (`R 4.6.2`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`) on NCBI GRCh38.p13 integer counts (`31,154` modeled genes). All 64 libraries span `15.2M` to `27.6M` counts with nuclear rRNA `0.00%` to `1.85%` and zero shallow outliers. Automated pair QC (`tables/pair-qc.tsv`, `figures/qc-sheet.png`) flags two units: `zfh028` (`reversed_pair`, PC1 `+16.9` to `-35.3`, top-500 pair correlation `-0.67`) and `zfh018` (`sex_discordant`, somatic Y-chromosome loss in tumor from `178.6` to `9.4` CPM). |
| Reported results | Paired DESeq2 calls `13,138` genes at 5% FDR (`6,085` higher in HCC, `7,053` higher in adjacent liver), edgeR calls `13,663`, limma-voom calls `12,845`, and `11,515` agree in direction across all three methods (DESeq2 vs. edgeR Spearman `0.914`). Dropping `zfh028` (31 pairs) yields `13,446` DESeq2 hits and preserves all headline markers (`GPC3`, `CDC20`, `TOP2A`, `CLEC4G`, `CYP1A2`) and Hallmark pathways (`q < 2e-5`). |
| Interpretation | Highlights HBV-driven HCC etiology and notes that adjacent non-tumor liver is chronically HBV-infected and inflamed rather than healthy normal liver. |
| Reproduction | All saved tables and figures match `summary.json` (including SHA-256 hashes), `analyze_gse138485.R`, Figure 2, and Figure S3 (cohort `P05` in the multimodal PC-space benchmark). |

**Scientific source review.** Public GEO records confirm the 32 paired biopsies and clinical sex annotations. Automated pair-level PCA, correlation, and sex-marker screens catch the likely `zfh028` tumor/adjacent swap and `zfh018` somatic Y-loss directly in the public count deposit, while the 31-pair sensitivity fit demonstrates that cohort-level HCC biology remains stable when `zfh028` is excluded.

[Report](README.md) · [Analysis script](analyze_gse138485.R) · [Run summary](summary.json) · [Analysis tables](tables/)
