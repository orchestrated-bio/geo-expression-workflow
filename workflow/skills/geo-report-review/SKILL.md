---
name: geo-report-review
description: Evaluate a rendered GEO expression report against saved data, tables and records before sharing it.
---

# Step 5: Independent report review

Read the rendered report alongside its saved tables, `qc-sheet.png`, `sample-qc.tsv`, `pair-qc.tsv`, and run record (`run-record.json`).

## Audit checklist

- **Cohort and design:** Verify sample counts, pairing, exclusions, contrast direction, and statistical method against saved inputs.
- **Count and visual QC:** Check library depth, rRNA fraction, sex-marker concordance, and paired PCA direction against the reported QC summary.
- **Figures and links:** Confirm every reported number matches saved tables, every figure supports its caption, and all file links resolve.
- **Evidence and scope:** Check which primary sources were reviewed, whether missing evidence affects the conclusion, and whether claims stay within the study design.

## Record the review

Write the audit to `evaluation.md` using [workflow/evaluations/report-rubric.md](../../evaluations/report-rubric.md). State clearly whether the report rendered from saved artifacts and whether independent scientific review is complete.
