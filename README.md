# GEO Expression Workflow

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24792796.svg)](https://doi.org/10.5281/zenodo.24792796)

Validated agentic skills, reproducible Python/R runtime, benchmark datasets, and worked clinical examples accompanying our white paper **[How to trust AI for bioinformatics](https://orchestrated.bio/white-papers/geo-expression-workflow/)** ([Markdown](whitepaper/whitepaper.md) · [PDF](whitepaper/How-to-Trust-AI-for-Bioinformatics.pdf)).

<p align="center">
  <img src="whitepaper/images/drugadopt-validated-workflows.gif" width="540" alt="Animated overview of DrugAdopt validated workflows for public GEO gene expression analysis" />
</p>

## What is in this repository

- **[White paper](https://orchestrated.bio/white-papers/geo-expression-workflow/)** ([Markdown](whitepaper/whitepaper.md) · [PDF](whitepaper/How-to-Trust-AI-for-Bioinformatics.pdf)): Workflow design, four-panel visual audit, and seven-model benchmark results (644 total runs across study design, raw GEO coding, and visual QC).
- **[Technical supplement](whitepaper/technical-supplement.md)** and **[benchmark results](whitepaper/benchmark-results/README.md)**: Validation framework, DESeq2/edgeR/limma-voom sensitivity checks, planted-fault limits, and all 644 per-run benchmark TSVs.
- **[Workflow](workflow/README.md)**: Five modular agent skills (`geo-study-intake`, `geo-analysis-design`, `geo-paired-fit`, `geo-analysis-report`, `geo-report-review`), shared Python/R runtime, and 37 offline unit tests.
- **[Worked examples](worked-examples/README.md)**: Nine clinical NCBI GEO studies including the 32-patient HBV liver cancer study ([GSE138485](worked-examples/GSE138485/README.md)), colorectal tumor reference ([GSE143939](worked-examples/GSE143939/README.md)), cached inputs, QC verification sheets, and rendered HTML reports.

## Use the workflow

Clone this repository, restore the pinned R environment once ([runtime setup](workflow/runtime/README.md#setup)), and open your coding agent (Claude Code, Codex, Cursor, or another `AGENTS.md`-compatible client) in the repo root. Root [AGENTS.md](AGENTS.md) points your agent directly to [the workflow](workflow/README.md) and shared runtime, so no separate skill installation is required.

```sh
cd workflow/runtime && Rscript --vanilla setup.R
```

Then ask your agent to analyze a GEO accession and biological question, for example:

> Analyze `GSE138485`, comparing HBV-related hepatocellular carcinoma versus matched adjacent non-tumor liver within each patient.

Run the offline unit test suite from the repository root with:

```sh
python3 -m unittest workflow/evaluations/test_workflow.py
```

## License and citation

Free for personal, educational, and non-commercial research use under the [PolyForm Noncommercial License 1.0.0](LICENSE) (code and workflow skills) and CC BY-NC 4.0 (white paper text and figures). Commercial use requires a separate license from [Orchestrated Biosciences](https://orchestrated.bio) ([DrugAdopt](https://orchestrated.bio/drugadopt)).

Citation metadata is provided in [CITATION.cff](CITATION.cff) (Zenodo DOI: [10.5281/zenodo.24792796](https://doi.org/10.5281/zenodo.24792796)).
