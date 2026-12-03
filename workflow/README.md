# Gene expression workflow

Start with a scientific question and a GEO accession. This workflow turns public gene-expression studies into verified, reproducible analyses across five modular skills: study intake, analysis design, fitting and QC, reporting, and independent review.

## Quickstart

1. **Restore the pinned R environment** once (requires Python 3.11+ and R 4.6.x; Quarto 1.11.7+ optional for Quarto rendering):

```sh
cd workflow/runtime && Rscript --vanilla setup.R
```

2. **Open your coding agent in this repository** (root [AGENTS.md](../AGENTS.md) automatically loads the workflow and runtime paths) and prompt it with a GEO accession and biological question, for example:

> Analyze `GSE138485`, comparing HBV-related hepatocellular carcinoma versus matched adjacent non-tumor liver within each patient.

## Five-step workflow

| Step | Skill | What happens | Output |
| --- | --- | --- | --- |
| 1. Intake | [geo-study-intake](skills/geo-study-intake/SKILL.md) | Inspect GEO metadata, the paper, Methods, tables, and supplements; verify assay units and sample joins. | Source and sample inventory (`study.json`) |
| 2. Design | [geo-analysis-design](skills/geo-analysis-design/SKILL.md) | Verify patient pairs, check batch confounding, select an assay-appropriate method, and preview before fitting. | Approved preview (`preview.json`) or reviewed cohort export |
| 3. Fit & QC | [geo-paired-fit](skills/geo-paired-fit/SKILL.md) | Run the approved analysis, check library depth, nuclear rRNA, sex markers, and paired PCA (`qc-sheet.png`), and run cross-method and leave-one-pair-out sensitivity checks. | Results, QC, and sensitivity tables |
| 4. Report | [geo-analysis-report](skills/geo-analysis-report/SKILL.md) | Lead with verified results, visual checks, missing-QC caveats, and scope limits. | Standalone HTML/Markdown summary, Quarto report, and run record |
| 5. Review | [geo-report-review](skills/geo-report-review/SKILL.md) | Audit the report against saved tables, run records, and original sources using the [report rubric](evaluations/report-rubric.md). | Written audit (`evaluation.md`) |

## Bundled runner vs. external methods

Every assay follows the same cohort-verification, QC-disclosure, and review standard:

| Study type | Execution path | Details |
| --- | --- | --- |
| Two-level paired human or mouse bulk RNA-seq gene counts (`~ unit + group`) | **Bundled runner** (`geo.py prepare` -> `review` -> `run`) | Runs paired `DESeq2` or `edgeR` plus 3-method sensitivity (`DESeq2`, `edgeR`, `limma-voom`), leave-one-pair-out refits, and visual reports. See [runtime/README.md](runtime/README.md). |
| Microarrays (`limma`), batch-adjusted paired models, summed technical lanes, unpaired/interaction designs, or donor-aware pseudobulk | **Reviewed cohort export + external method** (`geo.py review-pairs`) | Exports aligned matrix, `samples.tsv`, and algebraic `nuisance_identifiability` check, then runs the approved assay-specific model under the same [report rubric](evaluations/report-rubric.md). |
