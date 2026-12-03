# How to trust AI for bioinformatics

Alex Nesta, PhD, Noel Cruz, and Prakash Narayan, PhD · Orchestrated Biosciences · December 2026

> **Summary:** AI has become incredibly competent at performing bioinformatics tasks. Trusting the work AI has done remains a genuine challenge, particularly in a professional workflow. Here we demonstrate agentic skills that bring reliability, reproducibility, and quick auditing to public GEO gene expression data through flexible quality control and error catching. These advanced capabilities, typically reserved for frontier models, can be achieved by faster, budget-friendly models using a well-designed workflow. The workflow in this white paper is available on GitHub, along with our benchmarks across seven AI models.

Tell your favorite AI to analyze an RNA-seq dataset, and it will produce a beautiful volcano plot. Why, then, do we still need bioinformaticians? The answer goes back to a 1979 IBM training slide: "A computer can never be held accountable, therefore a computer must never make a management decision." That standard holds in pharmaceutical R&D, where a single analysis can influence target selection or a clinical trial design. When patients and millions of dollars are on the line, "the AI ran the code" is not an answer. We need an approach that brings the speed and scalability advantages of AI while still allowing humans to authorize critical judgment decisions.

Our approach at Orchestrated Biosciences:

- Workflows built on best practices and stress-tested against diverse datasets
- Reliable identification of both real and synthetic data issues
- Analyses that are reproducible and visually reviewed by a human

## Why frontier AI models still need a workflow

Frontier models still need steering to run an analysis the way a scientist expects. Even if the final answer looks right, you cannot tell whether the model followed your team's standard pipeline. Public data are often messy. Mislabeled samples, low-quality sequencing runs, or swapped biopsies can be overlooked. When optimizing for scale, cheaper/faster models make critical mistakes that frontier models catch. We observed cases including mixing study arms and fitting confounded batches. By designing a structured workflow, we ensure models check for these kinds of issues and produce outputs optimized for human verification, not an incomprehensible source code document. We demonstrate that this tested structure also gives smaller models stronger capabilities, enabling fast and reliable scaling of agentic analyses.

## Building checks into the workflow

Analysis errors are not limited to code, because exploratory data analysis is an iterative process. AI enables flexible and adaptive checks, which are critical for interpreting publicly available data. Reading the published paper is often required to identify missing patient metadata, verify how biopsies were processed, and check for batch or sequencer differences that could dilute signal. Our workflow contains built-in checks like these. We will demonstrate how a workflow improves the analysis of paired RNA-seq data.

![](images/fig-1-workflow-overview.svg)

**Figure 1.** *Raw AI versus our validated gene-expression workflow. Without clear instructions, a frontier LLM may analyze data while neglecting proper sample pruning, which can lead to misinterpretation of the final results. Our workflow shows how systematically checking these edge cases produces more accurate outputs consistent with a reviewer's expectations.*

## Visual checks enable efficient review and confidence in the analysis

We believe almost all code review should be left to the compiler. Ensuring an analysis was done properly can be optimized by visualizing data intelligently. Our review process focuses on four visualizations: sequencing quality, dimensionality reduction, differential expression, and general mechanistic review with pathway enrichment. Figure 2 shows these four views for 32 patients with HBV-related liver cancer comparing matched tumor and adjacent non-tumor biopsies (GSE138485).

![](images/fig-2-worked-example-readout.svg)

**Figure 2.** *Visual audit of 32 patients with HBV-related hepatocellular carcinoma (GSE138485, matched tumor and adjacent non-tumor liver biopsies). (A) Sequencing quality: all 64 libraries fall between 15.2M and 27.6M reads with no shallow outliers. (B) Paired PCA: 31 pairs move left to right along PC1 while patient zfh028 runs backwards. (C) Differential expression: gene-level shifts agree across DESeq2, edgeR, and limma-voom, with HCC markers (GPC3, TOP2A) rising and liver endothelial and metabolic markers (CLEC4G, CYP1A2) falling even after dropping zfh028. (D) Pathway enrichment: cell-cycle pathways rise in tumors while xenobiotic metabolism and immune signaling sit higher in the HBV-infected adjacent liver.*

## Workflows enable fast models to match frontier accuracy

We tested seven production models offered by OpenAI, Anthropic, and DeepSeek across three benchmarks (644 total runs).

![](images/fig-3-workflow-vs-raw-ai.svg)

**Figure 3.** *Model accuracy on the 10-case GEO study design benchmark, comparing each model running alone against the same model using our workflow. Frontier models solved all 20 runs either way, while lower-cost models improved across the board and closed the gap with frontier accuracy.*

Adding our workflow brought lower-cost models close to frontier accuracy and eliminated confounded batch fits (Figure 3, Table 1). With our workflow, Claude Haiku caught a real cross-sex sample swap in a clinical study (GSE76203) that all seven models missed on their own.

| Benchmark | Frontier alone | Frontier + workflow | Lower-cost alone | Lower-cost + workflow |
| --- | --- | --- | --- | --- |
| Study design | 100% | 100% | 88% | **96%** |
| Raw GEO coding | No misinterpretations | No misinterpretations | 2 misinterpretations | **No misinterpretations** |
| Visual QC | No faults caught | **100% caught** | No faults caught | **88% caught** |

**Table 1.** *Performance across three benchmarks for frontier and lower-cost models (644 total runs across seven models).*

Visual quality control made the biggest difference. When given only differential expression tables, even frontier models approved swapped, shallow, and batch-split datasets without flagging a problem. Adding our four-panel visual review caught every fault on frontier models and 88% on lower-cost models. Automated count checks still have limits, since same-sex swaps between patients or mixed tissue samples leave no clear signature in the counts, so reviewing original sample records remains necessary. Full per-model scores and visual QC details are in the [technical supplement](technical-supplement.md#multimodal-pc-space-visual-fault-benchmark-december-1-2026).

## Outsource the boring stuff, keep the human judgment

Even with clean samples and repeatable code, biology still requires human judgment. Statistical packages often disagree on borderline hits in small cohorts, and messy public records routinely contain conflicting sample or tissue labels. Our workflow automates the tedious preparation and verification work, then hands those judgment calls to a scientist (Table 2).

| Handled by the workflow | Decided by the scientist |
| --- | --- |
| Reading GEO records, papers, and supplements to assemble patient pairs | Resolving conflicting sample or tissue labels in public records |
| Scanning Methods for sample handling, time points, and batch notes | Interpreting small or method-sensitive gene lists biologically |
| Running reproducible code and generating the four-panel QC sheets | Judging whether the study design answers the drug-program question |

**Table 2.** *Division of labor between the validated workflow and the reviewing scientist.*

## Validated workflows are the foundation of DrugAdopt

With a validated workflow in place, a translational or business development team can screen a dozen public biopsy studies for an external asset or new indication in an afternoon, keeping solid biological signals while filtering out confounded designs and swapped deposits. Inside [DrugAdopt](https://orchestrated.bio/drugadopt) we apply this same build-and-verify approach across clinical trials, human genetics, safety, pharmacology, and transcriptomics.

---

**Supporting materials:** [Technical supplement](technical-supplement.md) · [Benchmark scores and audit](benchmark-results/README.md) · [Worked examples](../worked-examples/README.md) · [Downloadable workflow and code](../workflow/README.md)
