# GEO Paired Gene Expression Workflow

When asked to analyze a public NCBI GEO gene-expression study in this repository, follow the five-step workflow in [workflow/README.md](workflow/README.md) using the shared Python and R runtime in [workflow/runtime/](workflow/runtime/README.md).

## Execution order

Read and follow each skill in sequence:

1. **Study intake:** [workflow/skills/geo-study-intake/SKILL.md](workflow/skills/geo-study-intake/SKILL.md)
   Verify GEO metadata, assay units, primary paper Methods, and supplements before proposing a design.
2. **Analysis design:** [workflow/skills/geo-analysis-design/SKILL.md](workflow/skills/geo-analysis-design/SKILL.md)
   Verify matched pairs, check algebraic batch confounding (`nuisance_identifiability`), select an assay-appropriate method, and preview before fitting.
3. **Fit and QC:** [workflow/skills/geo-paired-fit/SKILL.md](workflow/skills/geo-paired-fit/SKILL.md)
   Run the approved analysis (`workflow/runtime/geo.py` for paired bulk RNA-seq or the approved external method for microarrays/custom designs). Inspect `qc-sheet.png` (neutral 4-panel visual QC verification sheet), `sample-qc.tsv` (depth, nuclear `rrna_pct`, mitochondrial `mt_rrna_pct`, `XIST` vs. Y-chromosome sex markers), `pair-qc.tsv` (`qc_flag`), three-method sensitivity (`DESeq2`, `edgeR`, `limma-voom`), and leave-one-pair-out refits.
4. **Report:** [workflow/skills/geo-analysis-report/SKILL.md](workflow/skills/geo-analysis-report/SKILL.md)
   Lead with verified numbers, visual QC findings, sensitivity checks, and honest scope limits.
5. **Independent review:** [workflow/skills/geo-report-review/SKILL.md](workflow/skills/geo-report-review/SKILL.md)
   Audit the finished report against saved tables, `run-record.json`, and primary sources using [workflow/evaluations/report-rubric.md](workflow/evaluations/report-rubric.md).

## Shared runtime

- Python/R entry point: `workflow/runtime/geo.py` (`prepare`, `review`, `run`, `review-pairs`, `export`)
- First-time R environment setup: `cd workflow/runtime && Rscript --vanilla setup.R` (pins R `4.6.x`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`)
- Offline unit tests: `python3 -m unittest workflow/evaluations/test_workflow.py`
