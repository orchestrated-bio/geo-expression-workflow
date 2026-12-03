# Blood immune cell expression after vitamin D₃

[GSE260981](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260981) · DeepSeek V4.1 Flash · 21 matched pairs · December 1, 2026 workflow

**Public counts supported 21 complete pairs. Of the 417 genes that met 5% FDR, 207 stayed below that threshold in all 21 pair omissions.**

How did peripheral blood mononuclear cell expression change one day after a vitamin D₃ bolus?

## Results

The DESeq2 (`1.52.0`, `alpha = 0.05`) fit modeled 27,434 genes. Of 15,201 with adjusted p-values, 417 met 5% FDR.

![Volcano plot of follow-up versus baseline. The gene labels mark up to four discoveries per direction.](figures/volcano.png)

[Full results](tables/results.tsv.gz)

In all three methods (`DESeq2 1.52.0`, `edgeR 4.10.1`, `limma-voom 3.68.4`), 316 genes met 5% FDR with the same direction. Top volcano shifts include lower `JDP2`, `PID1`, `TNFAIP3`, and `PDK4` alongside higher `S1PR1`, `GIMAP7`, `GIMAP6`, and `DENND2D`. Among markers highlighted in the original study's Figure 2, `THBS1` meets 5% FDR across all three methods while `ITGB3` and `MYLK` meet 5% FDR in DESeq2 only. Day 0 was each participant’s baseline. A contemporaneous comparison group would help separate supplementation from other changes over the day. [Method comparison](tables/method-results.tsv.gz) · [Original study](https://doi.org/10.1038/s41598-024-68741-9)

## Sample selection and QC

The GEO series lists 50 specimens. Five had no public count column and three had counts with no eligible mate. The analysis compared day 1 with day 0 in the remaining 42 specimens. The paper’s in vitro experiment used cells from the same participant cohort under a separate exposure. This report uses the in vivo samples.

Library totals ranged from `1.80M` to `27.52M` counts, with `19,622` to `27,828` detected genes per library. Automated December 1 count QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`, `figures/qc-sheet.png`) flags **5 of 21 units** and surfaces three count-level quality findings that should be weighed before biological follow-up:
- **`high_rrna` (4 pairs: units `2`, `14`, `15`, and `17`):** All 8 libraries sit isolated on the right of PC1 (`62.6%` variance, `PC1 = +38.3 to +50.4`) with **`85.49%` to `90.64%` nuclear cytoplasmic rRNA** (`87.6%` to `92.4%` including mitochondrial `MT-RNR1`/`MT-RNR2`, leaving only `1.72M` to `2.58M` non-nuclear-rRNA reads and ~5,000 fewer detected genes), compared with `4.56%` to `15.69%` nuclear rRNA in the remaining 17 pairs (`PC1 = -16.2 to +1.5`). Mitochondrial 12S rRNA (`MT-RNR1`, Entrez `4549`) is called significant in DESeq2 (`padj = 0.0056`) and edgeR (`FDR = 0.043`). Because each affected donor has both Day 0 and Day 1 in the same cluster, patient fixed effects absorb baseline offsets, yet a sensitivity refit excluding those four pairs is warranted before downstream interpretation.
- **`shallow_library` (1 pair: unit `4`):** Day 1 library `GSM8129085` holds `1.80M` total counts (`6.36x` shallower than its `11.46M` Day 0 mate `GSM8129060`).
- **Sex-marker concordance and unit `25` sensitivity:** PC2 (`13.6%` variance) separates biological sex cleanly with `21/21` sex concordance (`11` female, `10` male; zero cross-sex swaps). Unit `25` Day 1 (`GSM8129105`, male, `Y-chr = 811.1 CPM`) shows trace `XIST` (`24.7 CPM` vs. `0.33` at Day 0) and drives the largest single-pair leave-one-out swing (`417` to `654` DESeq2 hits, vs. at most `458` for any other pair). All 21 pair connectors are drawn on both the QC sheet and PCA. Raw-read quality remains outside the count matrix.

![Neutral 4-panel QC verification sheet for GSE260981](figures/qc-sheet.png)

![PCA of the included samples with all 21 pair links drawn. Blue circles represent baseline. Orange triangles represent follow-up.](figures/pca.png)

## Sources and downloads

[Study paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11289414/)

[Samples and inputs](data/README.md) · [Expression matrix](data/counts.tsv.gz) · [Sample QC](tables/sample-qc.tsv) · [Pair QC](tables/pair-qc.tsv) · [PCA values](tables/pca.tsv) · [Results by method](tables/method-results.tsv.gz) · [Pair omission results](tables/pair-sensitivity.tsv.gz) · [Run record](run-record.json) · [Evaluation](evaluation.md)

[Download HTML report](worked-example.html?raw=1) · [Quarto source](worked-example.qmd)
