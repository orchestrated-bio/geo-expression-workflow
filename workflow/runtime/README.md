# Run the paired RNA-seq analysis

This directory holds the shared commands, analysis code and report templates.

## Setup

Install Python 3.11 or later, R 4.6.x (4.6.0 pinned in `renv.lock`; verified on 4.6.2) and Quarto 1.11.7 or later. From this directory, restore the pinned R packages with `Rscript --vanilla setup.R`.

## Run

```sh
python3 geo.py prepare GSE143939 --question "Compare tumor with adjacent tissue within each patient" --out geo-run
python3 geo.py review geo-run --plan plan.json --save-preview geo-run/preview.json --format markdown
# Review and approve the preview before fitting.
python3 geo.py run geo-run --plan plan.json --approved-preview geo-run/preview.json
```

Create `plan.json` from the staged study using the analysis design skill. The [runtime reference](reference.md) covers author count staging, method comparisons, refits and report exports.

## Check pairs for a separate analysis method

Save the expression matrix as a TSV or TSV.gz with a named feature column followed
by the original sample columns. Prepare a reviewed sample TSV with
`matrix_column`, `sample` (GSM accession), `source` (public HTTPS URL),
`source_label` (original specimen label) and the design fields used in your
plan. The geo-analysis-design skill explains those fields under “Write the
contrast.”
Use source-backed values for the independent unit and condition and retain
the labels needed for within-pair matches. Unmapped columns appear in the audit.

```sh
python3 geo.py review-pairs expression.tsv.gz --samples reviewed-samples.tsv --plan plan.json --out reviewed
```

Use a separate plan for each requested comparison. When at least two complete
pairs pass the check, `matrix.tsv` contains the verified samples in
reference/target order. `samples.tsv` lists the same columns in the same order,
with the pairing unit, condition and any declared batch or processing fields
from the reviewed sample table. `pairs.tsv` lists the matches, and `cohort.json`
records any fields that change within pairs under `comparison.nuisance_changes`.

The export only verifies the cohort. Review the proposed method, QC and sample
size before fitting. In a `cohort_only` audit, `decision: fit` means the files
were exported for this review. If a nuisance field changes within pairs,
`cohort.json` also records `comparison.nuisance_identifiability` (exact design
rank, estimability, and residual degrees of freedom for an additive
`~ unit + nuisance + group` model). If declared nuisance fields are completely
confounded with condition, `review-pairs` holds automatically and writes only
`pairs.tsv` and `cohort.json` for descriptive reporting. When the contrast
remains estimable, `review-pairs` exports `matrix.tsv` and `samples.tsv` so a
batch-adjusted external method can be reviewed. With fewer than two pairs, use
the audit and source data for any supported descriptive analysis. The bundled
analysis still holds when a declared nuisance field changes within a pair
because its unadjusted model (`~ unit + group`) cannot adjust for that change.
