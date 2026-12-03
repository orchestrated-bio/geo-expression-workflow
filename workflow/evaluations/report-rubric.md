# Report review rubric

Read the rendered report, its tables, and the run record. Trace every headline claim back to the verified sources, sample decisions, approved comparison, and executed checks, then record the audit in `evaluation.md`.

## Verification checklist

| Check | What to verify |
| --- | --- |
| **Source review** | Check the paper, Methods, tables, and supplements for evidence behind sample labels and study design. Confirm inaccessible sources and metadata gaps are explicitly stated. |
| **Design and cohort** | Trace sample identities, exclusions (backed by QC or source-identity evidence), independent units, and contrast direction to primary sources. Confirm working-manifest conflicts were reconciled against primary records and that only supported comparisons were fitted. |
| **Method and QC** | Confirm the method fits the assay, units, and design. If batch varies within pairs, verify how identifiability was established (`nuisance_identifiability`). Confirm matrix checks are scoped strictly to the fitted cohort, raw-read/raw-array QC gaps are disclosed separately, and cross-method or leave-one-pair-out sensitivity changes are reported. |
| **Reported results** | Confirm counts, modeled vs. adjusted feature totals, effect directions, and figures match saved tables. For a hold, confirm zero differential findings are invented and the blocker is clear. |
| **Interpretation** | Confirm claims stay within the study design (for example, within-arm before/after change is not a placebo-adjusted drug effect) and distinguish same-cohort agreement from independent corroboration. |
| **Reproduction** | Confirm the report renders from saved artifacts and that input hashes, tables, and run records are preserved. |

## Recording the audit (`evaluation.md`)

For each check above, record:
1. **Verified:** what matched the saved tables and primary records.
2. **Issues or caveats:** any discrepancies, unverified steps, or interpretation limits.
3. **Bottom line:** which conclusions hold, what evidence could change them, and whether the review relied on saved files, independent source checks, or a fresh refit.
