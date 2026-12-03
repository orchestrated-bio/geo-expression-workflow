---
name: geo-analysis-design
description: Define a GEO expression contrast, verify the analysis cohort, and prepare a reviewable preview before fitting.
---

# Step 2: Analysis design

## 1. Define the cohort and contrast

- State the biological question and each comparison needed to answer it, recording the assay, tissue, independent biological unit, and contrast direction (numerator minus denominator).
- Build the cohort from verified primary-source sample matches, using code to join and check sample records when files are available.
- Reconcile any local manifest discrepancy against authoritative GEO or paper records and cite the primary source.
- Check sample pairing and potential batch confounding before fitting. Never exclude a clean sample without documented QC or source-identity evidence.

## 2. Choose an assay-appropriate method

Pick a method that matches the assay, units, and study structure:

- **Unadjusted paired human/mouse bulk RNA-seq counts:** use the bundled runner (`DESeq2` or `edgeR`). When using an author count file with the bundled runner, check it first with `python3 workflow/runtime/geo.py inspect-author` and record the units, exclusions, and method.
- **Normalized microarrays:** use donor-blocked `limma`.
- **Verified technical lanes from the same prepared library:** sum counts to one library-level observation while keeping biological N unchanged.
- **Estimable batch varying within pairs:** fit a batch-adjusted paired model (for example `~ unit + batch + group`).
- **Unpaired, interaction, log-TPM, or pseudobulk designs:** route to an appropriate external model.

For any separate paired method outside the bundled runner, export and verify the cohort with `python3 workflow/runtime/geo.py review-pairs` and inspect the exported matrix, `samples.tsv`, and `nuisance_identifiability` before fitting. See the [plan reference](references/plan.md) for JSON examples.

## 3. Preview before fitting

For the bundled runner, generate a reviewable preview and obtain approval before running the fit:

```sh
python3 workflow/runtime/geo.py review <run-dir> --plan <plan.json> --save-preview <preview.json> --format markdown
```

Show the verified cohort, contrast, QC gaps, and method. Any change to inputs, pairing, or method requires a fresh preview.

## 4. When to fit vs. when to hold

Evaluate each requested comparison separately:

- **Proceed with a fit** when an appropriate method, verified cohort, and identifiable contrast are established. Treat unavailable full-text supplements, missing raw-read/raw-array QC, or pending execution-time matrix QC as documented limitations rather than automatic holds.
- **Hold a comparison** (and pass supported descriptive results to **geo-analysis-report**) only when a real blocker prevents inference: complete confounding, insufficient independent replicates, unresolvable primary-record conflicts essential to the contrast, missing or incompatible expression data, or a non-expression assay.

## Planning without terminal access

If you do not have terminal access, ask for `study.json` from the analyst's local `prepare` run, return a proposed plan plus the `review` command, and flag any sample joins you could not verify. Use the saved preview to report verified pairs and the saved fit to report results.

The shared runtime lives at `workflow/runtime/`.
