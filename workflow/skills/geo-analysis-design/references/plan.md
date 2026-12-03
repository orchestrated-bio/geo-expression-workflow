# Analysis design reference

Use this guide alongside [geo-analysis-design/SKILL.md](../SKILL.md) and the [intake guide](../../geo-study-intake/references/intake.md) when preparing a fit or hold plan.

## 1. Read the study and choose the inputs

- Every fit requires verified sample identities, measurement units compatible with the chosen method, and an identifiable contrast.
- Use the donor, patient, or biological replicate as the independent unit.
- **Bundled runner (`geo.py run`):** handles human or mouse bulk RNA-seq gene counts in a two-level paired comparison (`~ unit + group`) with one library-level observation per unit and condition.
- **External methods (`geo.py review-pairs` or reviewed sample ledger):** handle normalized microarrays (`limma`), library-level collapsed technical lanes, batch-adjusted paired designs, and unpaired, interaction, log-TPM, or pseudobulk analyses.
- Reconcile any secondary/local working manifest conflict against authoritative primary GEO or paper records and cite the primary source. If a public source resolves missing metadata, stage a crosswalk via `geo.py annotate` before planning or staging author counts.
- Check the full GEO supplement list as well as `author_count_candidates`, confirm measurement units in the paper or deposit, and use one compatible matrix per fit.

## 2. Inspect and stage an author count file

A fit plan can include an `author_counts` object matched against the deposit and `study.json`:

```json
{
  "author_counts": {
    "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE1nnn/GSE1234/suppl/counts.tsv.gz",
    "units": "raw_counts",
    "gene_id_column": "GeneID",
    "sample_columns": [2, 9],
    "sample_key": ["visit code", "participant"],
    "key_separator": "_"
  }
}
```

### Author-count fields and unnamed-column options
- `units`: set to `raw_counts` or `estimated_counts` (fractional estimates are supported via `edgeR`). TPM, FPKM, and transformed matrices require a different route.
- `sample_columns`: optional inclusive 1-based column range to select one assay block inside a mixed deposit.
- `sample_key`: omit when headers are GSM accessions; otherwise list exact staged metadata or reviewed annotation fields in header order.
- **Unnamed leading row names before a named gene ID:** set `implicit_row_names: true` and keep `gene_id_column` on the named gene column (column 1 is outside `sample_columns`).
- **Unnamed leading gene ID column (no header name):** set `gene_id_column: ""` and `implicit_gene_id: true` (column 1 is included in sample positions).
- `exclude_gene_ids`: map any unresolved gene ID to a written reason; staged files record exact excluded row numbers.

### Inspection and staging commands
1. Run `python3 geo.py inspect-author <run-dir> --plan <run-dir>/plan.json` to check column-to-GEO matches, units, extra samples, and row issues.
2. Pin the inspected hash in `author_counts.sha256` and re-run inspection after any adjustment.
3. If the crosswalk needs correction, pass a complete replacement TSV to `python3 geo.py annotate <run-dir> <corrected.tsv> --out <new-run-dir>` and generate a fresh preview there.
4. Once inspection passes, run `python3 geo.py stage-author <run-dir> --plan <run-dir>/plan.json`.

## 3. Choose the statistical method

### Bundled bulk RNA-seq runner (`DESeq2` or `edgeR`)
Set `method_choice` with `primary` (`DESeq2` or `edgeR`) and a `reason` tied to units, design, or replication intent:

```json
"method_choice": {
  "primary": "edgeR",
  "reason": "The authors deposited fractional estimated counts. The edgeR fit preserves them."
}
```

- Without an explicit choice, the runner defaults to `DESeq2` for NCBI counts and `edgeR` for reviewed author counts; fractional estimates always use `edgeR`.
- For integer counts, the runner also executes a 3-method sensitivity panel (`DESeq2`, `edgeR`, and `limma-voom`) on the exact same pairs, contrast, and input genes.
- Keep the primary choice fixed after preview approval; changing the primary method requires a new preview.

### Assay- and design-appropriate external methods
Whenever the study structure falls outside the bundled unadjusted paired count model, propose an appropriate external method, show the verified cohort, design formula, and checks before fitting, and audit outputs with the same [report rubric](../../../evaluations/report-rubric.md):

- **Normalized microarray intensities:** propose donor-blocked `limma`, noting preprocessing (for example GCRMA, RMA, or ComBat), within-pair batch stability, and probe-set versus gene reporting.
- **Verified technical lanes from the same prepared library:** sum lane counts to one library-level observation before fitting, record the lane-to-library mapping, and keep biological N equal to donors or pairs (never treat technical lanes as biological replicates).
- **Batch or processing variables changing within pairs:** export the aligned matrix and sample table via `geo.py review-pairs` and inspect `comparison.nuisance_identifiability`. When `estimable: true` with positive `residual_df`, fit an appropriate batch-adjusted model (such as `~ unit + batch + group` in `DESeq2`, `edgeR`, `limma-voom`, or `limma`). When completely confounded (`estimable: false`), hold the fit and report descriptively.
- **Unpaired, multi-group, interaction, pseudobulk, or log-TPM matrices (when raw counts are absent):** select an external model matched to the units and biological replicate structure rather than forcing an unnecessary hold.

## 4. Write the contrast

The effect direction is always **numerator minus denominator**, using exact field names and label values from `study.json`:

```json
{
  "accession": "GSE000000",
  "decision": "fit",
  "unit_field": "donor id",
  "condition_field": "visit",
  "denominator": "Baseline",
  "numerator": "Follow-up",
  "filters": {},
  "same_within_pair": [],
  "nuisance_fields": []
}
```

- Pass study-level matching rules (such as same biopsy site) via `--same-within-pair` during staging and list them in `same_within_pair`.
- Use optional `display_labels` (`numerator`, `denominator`) for readable plots while keeping exact source codes in the contrast.
- Carry declared batch/processing fields into `nuisance_fields`. The bundled runner holds if a declared nuisance field varies within a pair; `review-pairs` computes exact `nuisance_identifiability` and exports estimable cohorts cleanly.
- If a plan includes `proposed_pairs` (`[denominator GSM, numerator GSM]` rows), the runner verifies every accession and visit label against the matrix and holds on any mismatch.
- For separate comparisons in the same study, use a separate reviewed cohort and plan per comparison; scope any sample conflict only to the comparison that depends on it.

## 5. When to fit versus when to hold

- **Proceed with a fit** (bundled or external) when a valid method matches the assay and units, verified primary metadata support at least three complete independent pairs (for paired differential expression, unless another valid design applies), and the contrast is identifiable.
- **Treat as documented limitations (not automatic holds):** inaccessible paywalled papers or supplements, missing raw-read/raw-array QC, or execution-time matrix QC when primary GEO records and verified expression inputs already establish the cohort.
- **Never exclude clean samples without evidence:** retain verified clean samples unless documented QC or source-identity evidence justifies exclusion; use sensitivity analysis to evaluate unusual samples.
- **Hold a comparison** (and report supported descriptive facts only) when no valid method matches the assay/units, fewer than three complete independent pairs remain for a paired fit, a nuisance factor is completely confounded with condition, essential primary-source specimen labels conflict internally without resolution, or expression inputs are missing or unusable:

```json
{"accession":"GSE000000","decision":"hold","reason":"Explain the missing evidence or unsupported design."}
```

For a hold due to missing count input, set `hold_kind: "missing_counts"` and include the intended contrast fields so the runner checks NCBI matrix coverage and records `count_sources`.

## 6. Record publication and sequencing QC checks

### `publication_review`
Record all five entries (`paper`, `methods`, `tables`, `supplements` with `checked` / `not_found` / `unavailable`, and `metadata` with `found` / `not_found` / `unverified`), with a concise `finding` and public HTTPS `source` URL for every completed check:

```json
{
  "publication_review": {
    "paper": {"status": "checked", "finding": "The paper confirms the deposited cohort.", "source": "https://example.org/paper"},
    "methods": {"status": "checked", "finding": "Methods describe surgical resection and paired specimens.", "source": "https://example.org/paper#methods"},
    "tables": {"status": "checked", "finding": "Table 1 describes the separate validation cohort.", "source": "https://example.org/paper#table-1"},
    "supplements": {"status": "checked", "finding": "Table S1 lists the sequencing sample codes.", "source": "https://example.org/supplement"},
    "metadata": {"status": "found", "finding": "All ten staged libraries match five donor codes in Table S1.", "source": "https://example.org/supplement"}
  }
}
```

Add an optional `comparison` entry when the paper reports a relevant endpoint so the worked example displays published context beside the fit.

### `sequencing_qc`
Available keys are `rna_integrity`, `alignment_assignment`, `rrna`, `strandedness`, and `gene_body_coverage`, each marked `reported` (with public HTTPS `source`) or `unavailable` (left-out fields stay `unverified`):

```json
{
  "sequencing_qc": {
    "rna_integrity": {
      "status": "reported",
      "finding": "The supplement reports per-sample RIN for the selected libraries.",
      "source": "https://example.org/supplement"
    },
    "rrna": {
      "status": "unavailable",
      "finding": "The deposit lacks rRNA fractions for the selected libraries."
    }
  }
}
```
