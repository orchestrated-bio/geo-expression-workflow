# Worked examples

All nine worked examples below run the current **December 1, 2026 workflow** (`R 4.6.2`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`) with automated nuclear rRNA read-fraction screening (`rrna_pct`), `XIST` vs. Y-chromosome sex-marker concordance, per-pair correlation anomaly screening (`tables/pair-qc.tsv`), paired PCA with all pair connectors drawn (`figures/pca.png`), and the neutral 4-panel monochrome visual QC verification sheet (`figures/qc-sheet.png`).

Start with the [HBV liver cancer worked example](GSE138485/README.md) ([Evaluation](GSE138485/evaluation.md)), featured in Figure 2 of the white paper and Figure S3 of the technical supplement, or the [colorectal tumor reference example](GSE143939/README.md) ([Evaluation](GSE143939/evaluation.md)). Open any study to read its report and inspect its QC verification sheet, PCA, and volcano plots directly on GitHub.

| Study | Model / role | Decision to inspect | Automated QC flags | Evaluation |
| --- | --- | --- | --- | --- |
| [GSE138485](GSE138485/README.md) | Reference (32 pairs) | HBV-HCC tumor vs. adjacent liver; pair swap and Y-loss screening | 2 flagged (`zfh028` reversed pair; `zfh018` somatic Y-loss) | [Evaluation](GSE138485/evaluation.md) |
| [GSE143939](GSE143939/README.md) | Reference (5 pairs) | Paired colorectal tumor vs. adjacent mucosa (`alpha = 0.05`) | 0 flags (12.5%–36.6% total-RNA rRNA; 5/5 sex concordant) | [Evaluation](GSE143939/evaluation.md) |
| [GSE136757](GSE136757/README.md) | GPT-6.2 Sol (5 pairs) | Use limma for normalized psoriasis microarray intensities | 0 flags (5/5 Affymetrix sex-probe concordant) | [Evaluation](GSE136757/evaluation.md) |
| [GSE231692](GSE231692/README.md) | GPT-6.1 Terra (10 pairs) | Check sample and visit IDs; hair-follicle PC1 vs. swaps | 0 flags (10/10 sex concordant; hair-follicle PC1 variance) | [Evaluation](GSE231692/evaluation.md) |
| [GSE235174](GSE235174/README.md) | GPT-6 Luna (4 pairs) | Recover a fourth COPD rehabilitation pair from author counts | 0 flags (mRNA-only matrix; 0 hits at 4 pairs) | [Evaluation](GSE235174/evaluation.md) |
| [GSE250355](GSE250355/README.md) | Claude Opus 5.5 (6 pairs) | Check three-method and omission stability in denosumab biopsies | 0 flags (6/6 female concordant) | [Evaluation](GSE250355/evaluation.md) |
| [GSE202295](GSE202295/README.md) | Claude Sonnet 5.5 (20 pairs) | Match author library IDs for a skeletal muscle cycling study | 0 flags (0.0% nuclear rRNA; 20/20 male concordant) | [Evaluation](GSE202295/evaluation.md) |
| [GSE253495](GSE253495/README.md) | Claude Haiku 5.5 (3 pairs) | Interpret small-n upadacitinib monocyte calls across methods | 0 flags (3/3 female concordant) | [Evaluation](GSE253495/evaluation.md) |
| [GSE260981](GSE260981/README.md) | DeepSeek V4.1 Flash (21 pairs) | Handle missing columns, ribo-depletion failure, shallow library | 5 flagged (pairs `2, 14, 15, 17` high rRNA 85%–91%; pair `4` 1.80M shallow) | [Evaluation](GSE260981/evaluation.md) |

See the [matched benchmark](../whitepaper/benchmark-results/README.md) for head-to-head comparisons across models using the current December 1 workflow.
