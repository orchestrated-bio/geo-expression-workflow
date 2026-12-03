---
name: geo-analysis-report
description: Turn saved GEO expression results or a documented analysis limitation into a concise, reviewable report.
---

# Step 4: Write the report

## 1. Lead with the answer and limits

- Put the biological question, main result, and key limitation first.
- Report the number of complete pairs, the contrast direction, and the counts of modeled features and adjusted p-value features separately.
- Verify that all sample counts, missing visits, and diagnostic ranges match the exact fitted cohort.

## 2. Show visual checks and QC flags clearly

- Include the figures needed to verify the analysis: the neutral 4-panel `qc-sheet.png` verification sheet, paired PCA, and a result figure matching the claim.
- Surface any `qc-sheet.png`, rRNA-fraction, sex-marker, shallow-library, or reversed-pair flags prominently next to the cohort summary.
- Document every sample exclusion with its QC or source-identity evidence, and note any consequential differences across statistical methods or leave-one-pair-out refits.
- Disclose missing raw-read or raw-array QC separately from matrix-level checks, and keep within-cohort associations distinct from causal treatment effects.

## 3. Scope each comparison and link artifacts

- Give each comparison its own sample counts and limitations. If a comparison was held, report only supported descriptive facts and state what evidence would be needed to fit it.
- Link the exact input files, saved analysis tables, and separate run record (`run-record.json`).
- For the bundled runner, link the worked example summary and full report in `report/` (plus any generated slides or audit archive), then hand the rendered report to **geo-report-review**.
