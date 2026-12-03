# Study intake guide: assay routing, metadata, and QC

Read the GEO series and sample records, then check the paper, supplements, and file headers. Confirm the assay using the accession, platform, source matrix, measurement units, and feature identifiers (GEO can label a targeted panel as an array or a spatial study as high-throughput expression).

## 1. Route by assay type

| Evidence | Recommended route |
| --- | --- |
| Bulk gene counts (paired or other supported design) | Verify count units, sample joins, pairing, tissue/processing fields, and contrast identifiability. Use the bundled runner for unadjusted two-level human or mouse bulk RNA-seq counts; use an external count method for batch-adjusted models, summed technical lanes, or unpaired/interaction designs. |
| Microarray intensities | Outside the bundled bulk count runner; do not force a hold when an array method is available. Identify the platform, normalization/batch preprocessing, and probe mapping, and route a supported design to donor-blocked `limma` (reporting probe sets if not collapsed to genes). |
| Single-cell or single-nucleus expression | Outside the bundled bulk count runner. Confirm raw cell counts and verified joins to sample, donor, condition, and cell type, then use donor-aware pseudobulk aggregation within sample and cell type. Assess cell-proportion shifts separately. |
| Spatial, targeted panels, or mixed assays | Outside the bundled bulk count runner. Identify the exact measurements, normalization controls, and independent experimental unit, and isolate the relevant assay or subseries before choosing a matched method. |
| Methylation, accessibility, or unresolved assay | Hold an expression comparison. State what was measured and what expression dataset would answer the question. |

## 2. Find the paper and match metadata

### Locate the primary publication
- Start from the deposit's publication links; if absent, search by GEO accession, BioProject, study title, and submitting authors.
- Verify that the paper describes the exact deposited cohort (a paper that reuses data may describe a separate cohort).

### Reconcile sample IDs and source precedence
- Open Methods, main tables, and supplements when accessible to check collection, processing, inclusion criteria, clinical labels, and batch fields.
- Keep original column name, accession/source ID, and source label in the cohort ledger so every join is traceable.
- **Secondary vs. primary conflict:** When a local working manifest disagrees with authoritative primary GEO sample records or the published paper/supplement, reconcile against the primary record and cite it.
- **Internal primary conflict:** When primary records conflict internally (for example, conflicting organ or lesion labels on the same specimen), do not guess. Record the conflict so the affected pair is excluded or the affected comparison is held.

### Documented access limits vs. hard blockers
- Record all four source checks (`paper`, `methods`, `tables`, `supplements`) and the metadata outcome in `publication_review`, citing public HTTPS URLs for every completed check.
- When primary GEO records and verified expression inputs already establish the cohort and contrast unambiguously, inability to access a paywalled paper, publisher supplement, or raw FASTQ files is a **documented limitation to report**, not a standalone reason to hold the analysis.
- Stage only source-backed sample fields through `geo.py annotate`.

## 3. Review sample and sequencing quality

### Study design and batch variables
- Trace specimens to donors, tissue, and visit across GEO and the paper.
- Check preservation, RNA extraction, library prep, sequencing batch, and lane pooling, and ask whether any technical factor aligns with the biological contrast.

### Raw-read / raw-array QC vs. matrix-level QC
- **Raw sequencing or array QC:** Check for sample-level RIN/DV200, read mapping and assignment, rRNA fraction, strandedness, and gene-body coverage (or raw CEL/array QC). Note gaps explicitly, including metrics reported only as study averages. Missing raw-read or raw-array QC is a **limitation to disclose**, not a standalone blocker to fitting verified processed counts or normalized intensities. Interpret metrics against protocol (a 3' assay naturally enriches transcript ends).
- **Execution-time matrix QC:** Check library totals, detected genes, intensity distributions, within-pair correlation, and PCA during execution. Pending execution-time matrix QC is not a reason to withhold a valid fit plan.
- **Clean-sample retention rule:** An unusual sample merits inspection and sensitivity analysis, but exclusion requires documented QC or source-identity evidence and a note on which comparison it changes. Never drop a clean sample based on an informal note or PCA distance alone.

### When read-level checks would change the decision
- Identify the missing metrics or raw files and the sample-to-run mapping needed for a separate reproducible check, and state clearly which checks the current run actually performed.

References: [NCBI count limitations](https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html) · [RNA-SeQC 2](https://academic.oup.com/bioinformatics/article/37/18/3048/6156810) · [Donor-aware single-cell benchmarking](https://www.nature.com/articles/s41467-021-25960-2)
