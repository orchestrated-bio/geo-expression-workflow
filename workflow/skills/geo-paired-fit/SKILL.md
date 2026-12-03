---
name: geo-paired-fit
description: Run an approved paired expression analysis and check quality and sensitivity to the method or sample pairs.
---

# Step 3: Fit and quality control

Start from the approved plan. If the inputs, pairing, or design changed, return to **geo-analysis-design** for a fresh preview.

## 1. Run the approved analysis

- **Bundled bulk RNA-seq runner:** execute using the original approved preview:

```sh
python3 workflow/runtime/geo.py run <run-dir> --plan <plan.json> --approved-preview <preview.json>
```

- **External approved method:** run the agreed analysis and save the method, software version, inputs, design formula, QC outputs, and results tables for review.

## 2. Inspect visual and count-level QC

For RNA-seq count data, review three outputs together against your recorded sample decisions:

- `qc-sheet.png`: neutral 4-panel visual QC verification sheet
- `sample-qc.tsv`: library depth, detected genes, nuclear rRNA fraction (`rrna_pct`), mitochondrial rRNA fraction (`mt_rrna_pct`), and `XIST` vs. Y-chromosome sex markers
- `pair-qc.tsv`: within-pair PC1 shift, leave-one-out pair correlation, depth ratio, and `qc_flag`

Flag any of the following red flags immediately:

- **Reversed patient pair** in paired PCA or pair correlation
- **Cross-sex sample swap** (`XIST` vs. Y-chromosome mismatch within a donor)
- **Ribo-depletion failure** (nuclear cytoplasmic `rrna_pct >= 40%`)
- **Shallow or mismatched library** (`< 3M` total reads or `>= 5x` within-pair depth ratio)

For normalized microarrays or transformed matrices, check intensity distributions, within-pair correlation, and PCA. A PCA outlier or an informal study note alone is never enough to exclude a sample; run a sensitivity analysis when an unusual sample warrants closer inspection. Always record raw-read or raw-array QC gaps separately from matrix-level checks.

## 3. Check sensitivity and hand off

Review the same-cohort cross-method comparison (`DESeq2`, `edgeR`, `limma-voom`) and completed leave-one-pair-out refits when available. Report method disagreements or incomplete checks, and hand the saved tables, QC outputs, and report paths to **geo-analysis-report**.

See [workflow/runtime/README.md](../../runtime/README.md) for setup and resuming refits.
