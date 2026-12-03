# GSE143939 · Colorectal tumor versus adjacent tissue

[GSE143939](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143939) · Paired reference example · 5 matched pairs · December 1, 2026 workflow ([original study, *Cancer Letters* 2021](https://pubmed.ncbi.nlm.nih.gov/33979678/))

**Five complete colorectal tumor and matched adjacent-tissue pairs modeled 30,400 genes, with 8,376 DESeq2 hits at 5% FDR (`alpha = 0.05`) and 7,259 unanimous three-method hits.**

## Results

Paired DESeq2 (`~ unit + group`, tumor minus adjacent) on NCBI integer counts modeled 30,400 genes (`28,042` with adjusted p-values under `results(..., alpha = 0.05)`), calling **8,376 genes** at 5% FDR (`3,633` higher in tumor, `4,743` higher in adjacent tissue). Across methods, edgeR called `8,388`, limma-voom called `7,913`, and **7,259 genes** met 5% FDR in the same direction across all three packages. Across all five leave-one-pair-out refits, `8,375` of `8,376` kept direction and `5,288` stayed below 5% FDR.

> **Note on `8,376` vs. `8,340` in the white paper swap benchmark:** This reference fit uses `workflow/runtime/fit.R`, which passes `alpha = 0.05` to `DESeq2::results()` (`28,042` independent-filtered genes, `8,376` hits). The technical supplement swap test runs standard default `DESeq2::results()` (`alpha = 0.1`, `28,631` filtered genes) on the exact same count matrix and Wald p-values, giving `8,340` hits (which drops to `551` when one pair is flipped).

![Volcano plot of colorectal tumor versus adjacent tissue](figures/volcano.png)

Proliferation Hallmark sets (`E2F Targets`, `MYC Targets V1/V2`, `G2/M Checkpoint`, `mTORC1 Signaling`) rise strongly in tumors across all five pair omissions, while immune and normal-colon tissue programs sit higher in adjacent mucosa. (`Pancreas beta cells` ranks high in adjacent tissue in MSigDB Hallmark because normal colonic enteroendocrine markers such as `CHGA`, `PYY`, and `TPH1` overlap that gene set.)

## Sample selection and QC

GEO lists 12 specimens from six patients (`6` pairs reported in the paper). Patient `CDZ` (`GSM4276873` and `GSM4276879`) lacks columns in the public NCBI count matrix, leaving five complete paired patients (`DX`, `GDX`, `QXQ`, `XCZ`, `ZGT`).

Automated December 1 count QC (`tables/sample-qc.tsv`, `tables/pair-qc.tsv`) clears **0 of 5 pairs flagged**: library totals span `16.6M` to `26.0M` counts (`26,539` to `30,366` detected genes), nuclear rRNA spans `12.5%` to `36.6%` (consistent with ribo-depleted total/circRNA sequencing, leaving `11.5M` to `18.8M` non-rRNA usable reads in every library), all five pairs move left to right along PC1 (`62.0%` variance, median top-500 pair correlation `0.83`), and sex-marker checks confirm `5/5` concordance (`2` female pairs `DX`, `XCZ`; `3` male pairs `GDX`, `QXQ`, `ZGT`) separating cleanly along PC2 (`12.8%`).

![Neutral 4-panel QC verification sheet for GSE143939](figures/qc-sheet.png)

![Paired PCA of the five colorectal tumor and adjacent-tissue pairs](figures/pca.png)

## Sources and downloads

- [Download HTML report](worked-example.html?raw=1) · [Quarto source](worked-example.qmd) · [Report evaluation](evaluation.md)
- [Acquired data](data/) · [Sample QC](tables/sample-qc.tsv) · [Pair QC](tables/pair-qc.tsv) · [PCA values](tables/pca.tsv) · [Gene results](tables/results.tsv.gz) · [Hallmark pathways](tables/hallmark-results.tsv) · [Run record](run-record.json)
