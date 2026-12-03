# GSE138485 · HBV-related hepatocellular carcinoma versus adjacent non-tumor liver

Paired tumor versus matched adjacent non-tumor liver comparison across 32 HBV-related hepatocellular carcinoma (HCC) patients from [GEO GSE138485](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138485) ([original study, *Genome Medicine* 2020](https://pubmed.ncbi.nlm.nih.gov/33225985/)). Run on the **December 1, 2026 workflow** (`R 4.6.2`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`) with automated nuclear rRNA screening, `XIST` vs. Y-chromosome sex-marker concordance, per-pair correlation anomaly screening, and the neutral 4-panel visual QC verification sheet.

![Neutral 4-panel QC verification sheet for GSE138485](figures/qc-sheet.png)

*Neutral monochrome 4-panel QC verification sheet generated directly by `workflow/runtime/qc.R`: library depth and nuclear rRNA fraction (max 1.85%), paired PCA with all 32 links drawn, within-pair PC1 shift bars highlighting `zfh028`, and `XIST` vs. Y-chromosome sex-marker concordance highlighting `zfh018`.*

![Figure 2: Biological summary readout for GSE138485](../../whitepaper/images/fig-2-worked-example-readout.svg)

*Biological summary readout (Figure 2 of the white paper): library depth, paired PCA with patient `zfh028` annotated, volcano plot, and Hallmark pathway enrichment. See also the anonymized [Figure S3](../../whitepaper/images/fig-s3-neutral-qc-sheet.png) (cohort `P05` in the multimodal PC-space benchmark, where `zfh028` is `PT26` and `zfh018` is `PT16`).*

## Summary of verified results

- **Cohort:** 64 samples forming 32 matched tumor and adjacent non-tumor liver pairs (29 male, 3 female, ages 34 to 65), verified 1-to-1 against GEO GSM records (`GSE138485_gsm.txt`, SHA-256 `57d7d6b5...`) and the NCBI GRCh38.p13 count matrix (`39,376` input genes; `31,154` retained with total count >= 10).
- **Library QC and automated flags:** Total counts span 15.2M to 27.6M reads per library, with 22,368 to 27,275 detected genes, nuclear rRNA `0.00%` to `1.85%`, and zero shallow libraries (`tables/sample-qc.tsv`). Automated pair QC (`tables/pair-qc.tsv`) flags **2 of 32 units**: patient **`zfh028`** (`reversed_pair`: `GSM4184974` labeled adjacent liver and `GSM4184965` labeled tumor move directly backwards along PC1 from `+16.9` to `-35.3`, whole-transcriptome pair correlation `-0.51`, top-500 variable-gene correlation `-0.67`, matching swapped tumor/normal labels) and patient **`zfh018`** (`sex_discordant`: somatic Y-chromosome loss in tumor, dropping Y-panel CPM from `178.6` in adjacent liver to `9.4` in tumor with `XIST = 0`, alongside milder partial Y-loss in four other male HCC tumors).
- **Differential expression (`~ unit + group`):** Paired DESeq2 (1.52.0, `alpha = 0.05`) calls **13,138 genes** at 5% FDR (`6,085` higher in HCC, `7,053` higher in adjacent liver). Cross-method agreement is high: `edgeR` (4.10.1) calls `13,663`, `limma-voom` (3.68.4) calls `12,845`, and **11,515 genes** meet 5% FDR in the exact same direction across all three methods (`tables/method-results.tsv.gz`). Dropping `zfh028` in a 31-pair sensitivity fit yields `13,446` DESeq2 hits and preserves every headline marker and pathway.
- **Key HCC markers and pathways:** `GPC3` (`+5.23 log2FC`, `padj = 7.8e-41`), `CDC20` (`+4.18`, `9.8e-40`), and `TOP2A` (`+3.69`, `1.2e-34`) lead upregulated tumor genes, while liver sinusoidal endothelial (`CLEC4G`, `-8.28`, `5.1e-86`) and mature hepatocyte detoxification (`CYP1A2`, `-7.93`, `4.2e-45`) genes drop sharply (`tables/results.tsv.gz`). Cell-cycle Hallmark pathways (`E2F Targets`, `G2/M Checkpoint`, `MYC Targets V1/V2`) rise in tumors while `Xenobiotic Metabolism`, `Inflammatory Response`, `TNFa Signaling via NF-kB`, `Allograft Rejection`, and `Bile Acid Metabolism` sit higher in HBV-infected adjacent liver (`tables/hallmark-results.tsv`).

![Volcano plot of HBV-HCC tumor versus adjacent liver](figures/volcano.png)

![Paired PCA of all 32 HBV-HCC patient pairs](figures/pca.png)

## Reproducing from public NCBI GEO

Download the public NCBI GRCh38.p13 integer count matrix directly from GEO ([GSE138485_raw_counts_GRCh38.p13_NCBI.tsv.gz](https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE138485&format=file&file=GSE138485_raw_counts_GRCh38.p13_NCBI.tsv.gz)) and sample metadata from [GEO GSE138485](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138485), then run [analyze_gse138485.R](analyze_gse138485.R):

```sh
Rscript worked-examples/GSE138485/analyze_gse138485.R \
  GSE138485_raw_counts_GRCh38.p13_NCBI.tsv.gz \
  GSE138485_gsm.txt \
  worked-examples/GSE138485
```

## Files

- [Analysis script (R 4.6.2)](analyze_gse138485.R) · [Report evaluation](evaluation.md) · [Run summary](summary.json)
- [Sample QC, rRNA, and sex markers](tables/sample-qc.tsv) · [Paired PCA coordinates](tables/pca.tsv) · [Per-pair QC and flags](tables/pair-qc.tsv)
- [DESeq2 gene results](tables/results.tsv.gz) · [Three-method comparison (DESeq2, edgeR, limma-voom)](tables/method-results.tsv.gz) · [Hallmark pathway enrichment (32 pairs and 31-pair sensitivity fit)](tables/hallmark-results.tsv)

Computed on R 4.6.2 with `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`, `fgsea 1.38.0`, `msigdbr 26.1.0`, and `org.Hs.eg.db 3.23.1`.
