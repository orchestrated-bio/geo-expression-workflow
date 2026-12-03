---
name: geo-study-intake
description: Find GEO expression inputs and verify specimen metadata against the original paper before designing an analysis.
---

# Step 1: Study intake

Start by staging the GEO records and available expression files:

```sh
python3 workflow/runtime/geo.py prepare <GSE> --question "<question>" --out <run-dir>
```

## Verify the assay and metadata

- **Confirm the assay and units:** Check the GEO platform, file headers, and study Methods. Inspect author-supplied supplements as well as NCBI-generated count files.
- **Check the published paper:** Review the paper, Methods, tables, and supplements. Record which sources you inspected and whether each provided sample metadata.
- **Verify sample-to-column matches:** Match expression matrix columns against primary source labels for the biological unit (donor or patient), tissue or subgroup, and condition.
- **Reconcile conflicts against primary records:** If a local working manifest disagrees with authoritative GEO records or the published paper, follow the primary record and cite it. If primary records conflict internally, record the conflict rather than guessing before staging fields with `annotate`.

## Separate documented limits from blockers

- Record any gaps in sample identity, expression coverage, inaccessible supplements, or missing raw-read / raw-array QC.
- Treat paywalled papers, inaccessible optional supplements, or missing raw-read QC as **documented limitations**, not automatic holds, when primary GEO records and verified expression inputs already establish the cohort.
- Hand off the verified evidence and any unresolved questions to **geo-analysis-design**.

See the [intake guide](references/intake.md) for assay routing, metadata joins, and read-level QC details.
