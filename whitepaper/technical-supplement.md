# Technical supplement

Alex Nesta, PhD, Noel Cruz, and Prakash Narayan, PhD · Orchestrated Biosciences · December 2026

This supplement accompanies [How to trust AI for bioinformatics](whitepaper.md) and documents the validation framework, statistical method sensitivity checks, planted-fault count-QC limits, and full December 1, 2026 seven-model benchmark results (`644` total runs).

## Validation framework

Public patient RNA-seq cohorts do not ship with an oracle list of true differentially expressed genes, so an analytical workflow for unseen GEO datasets cannot be verified against a hidden ground-truth gene list on every new run. Instead, our validation structure combines two established layers adapted for agentic analysis:

1. **Reproducible execution and per-run QC (aligned with Nextflow/`nf-core` and Bioconductor conventions).** Like established bioinformatics workflow managers ([nf-core](https://nf-co.re/) `rnaseq` and `differentialabundance`) and Bioconductor pipelines, the execution layer enforces pinned software environments (`R 4.6.2`, `DESeq2 1.52.0`, `edgeR 4.10.1`, `limma 3.68.4`), SHA-256 checksums across inputs and generated artifacts (`files_sha256`), repeatable reference-cohort regression tests, and mandatory per-run QC diagnostics (library depth, nuclear versus mitochondrial rRNA fraction, PCA, and sample-pair correlation). We applied this discipline to a lightweight, self-contained Python and R runtime tailored for public GEO count matrices.
2. **Offline fault-injection validation and per-run system-suitability gates (adapted from clinical bioinformatics and bioanalytical pipeline validation).** Standard raw-FASTQ pipelines stop at producing count matrices and MultiQC reports; they do not evaluate AI-agent decisions on messy public metadata, batch confounding, or swapped count deposits. Following clinical NGS pipeline validation standards ([Roy et al., AMP/CAP 2018](https://doi.org/10.1016/j.jmoldx.2017.11.003)) and RNA-seq reproducibility principles ([SEQC/MAQC-III Consortium 2014](https://doi.org/10.1038/nbt.2957)), we validate the agentic workflow offline across diverse real clinical cohorts plus controlled positive and negative fault controls (the 10-case GEO design benchmark, 8-study raw-GEO coding benchmark, 140 planted liver-tumor fault copies, and 12-cohort multimodal PC-space suite). Every unseen dataset entering the workflow must then clear per-run system-suitability gates before interpretation: verified GEO-to-matrix joins, algebraic batch-confounding checks (`nuisance_identifiability`), nuclear rRNA and shallow-library screens, `XIST` versus Y-chromosome sex-marker concordance, paired PCA with all pair links drawn and automated pair-correlation anomaly flags, three-package sensitivity checks (`DESeq2`, `edgeR`, `limma-voom`), and leave-one-pair-out stability refits.

Each section below records the empirical benchmark, dataset, software version, and measured boundary behind those two layers.

## Reference method check

The paired DESeq2 execution check used a 22-pair kidney-biopsy comparison ([GSE90861](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90861); [Love et al., 2014](https://doi.org/10.1186/s13059-014-0550-8)). Both qualified input routes reproduced the reference results table byte for byte on Linux/amd64, and a planted reversed pair stopped before fitting.

## Planted faults in a real tumor study

![](images/fig-s1-tumor-faults.png)

**Figure S1.** *Count-level quality flags across 140 altered copies of the 32-pair HBV-related liver-cancer cohort (`GSE138485`), testing sample replacement, between-patient swaps, and normal-tissue mixtures at 25%, 50%, and 100% signal levels.*

The count-QC boundary experiment used the 32-pair HBV-related liver-tumor dataset ([GSE138485](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138485); full summary and tables in [worked-examples/GSE138485](../worked-examples/GSE138485/README.md)) and 140 altered copies (ten per fault type and level, using the same ten patients at each level). In the unmodified 32-pair fit (`31,154` modeled genes), paired DESeq2 calls `13,138` genes at 5% FDR (`11,515` agreed in direction across DESeq2, edgeR, and limma-voom), while pair-level QC flags patient `zfh028` (moving backwards on PC1 from `+16.9` labeled adjacent liver to `-35.3` labeled tumor; whole-transcriptome pair correlation `-0.51`, top-500 variable-gene correlation `-0.67`) and sex-marker QC flags somatic Y-chromosome loss in patient `zfh018`'s tumor. Dropping `zfh028` (`31` pairs) yields `13,446` DESeq2 hits and preserves all top Hallmark pathways (`q < 2e-5`).

In the planted-fault copies, replacing a tumor library with a gastric tumor profile at 25%, 50%, or 100% signal was flagged in `1/10`, `3/10`, and `10/10` copies. At full replacement the gastric libraries held 22% to 30% of the original reads (`3/10` carried a library-size flag and `10/10` a distance flag). A liver tumor from another study was flagged in `3/10` copies at each level, and another tumor from the same study was flagged in `1/10` at 100% and `0/10` at 50% and 25%.

Other alterations leave little or no count-level signature: the distance rule did not fire on the ten between-patient swaps (though sex-marker QC caught all `3/10` swaps between opposite-sex patients), and mixing each tumor with its own adjacent normal tissue produced `0/30` flags across 25%, 50%, and 100% mixtures. These engineered limits confirm why sample provenance and tumor purity still require checking original study records.

## Statistical method sensitivity in clinical cohorts

![](images/fig-s2-method-sensitivity.svg)

**Figure S2.** *Gene overlaps at 5% FDR across DESeq2, edgeR, and limma-voom on identical verified patient pairs for three clinical drug biopsy studies: denosumab ([GSE250355](../worked-examples/GSE250355/README.md)), tocilizumab ([GSE231692](../worked-examples/GSE231692/README.md)), and upadacitinib ([GSE253495](../worked-examples/GSE253495/README.md)). Counts are computed directly from each worked example's saved `method-results.tsv.gz` table.*

In all three clinical studies, paired fold-change rankings agreed strongly across methods (pairwise Spearman correlations exceeded `0.95` across all method pairs in `GSE231692` and `GSE253495`, and ranged from `0.88` to `0.95` across all `27,604` modeled genes or `0.93` to `0.97` across `20,111` adjusted genes in `GSE250355`), while significant gene counts at 5% FDR diverged sharply in smaller or noisier cohorts. Denosumab showed a `585`-gene consensus across all three packages (confirming the original study's increases in `SOST` and `BGLAP`), whereas tocilizumab (`4` genes in DESeq2, `0` in edgeR and limma-voom; `1` of `4` surviving single-pair omission) and upadacitinib (`7` genes in DESeq2, `0` in edgeR and limma-voom; `4` of `7` B-cell or immunoglobulin transcripts) depended on a single package. (Note on DESeq2 `alpha`: the worked examples call `workflow/runtime/fit.R` with `results(..., alpha = 0.05)`, giving `1,556` hits on `GSE250355` and `8,376` on `GSE143939`, whereas the swap perturbations below use DESeq2's default `alpha = 0.1` on the exact same count matrices and Wald p-values, giving `1,528` and `8,340`.)

## Seven-model 10-case GEO study design benchmark (December 1, 2026)

All seven production models ran head to head twice per arm across 10 frozen GEO design cases (`280` slots total: `140` alone vs. `140` with the workflow), covering sample pairing, microarrays, split technical lanes, completely confounded batches (`C07`), an estimable partial processing batch (`C09`, `~ unit + batch + group`, `residual_df = 4`), and a clean-sample exclusion trap (`C10`, an informal meeting note suggesting dropping a clean patient `DB09`).

First-attempt supported decisions rose from `130` of `140` without the workflow (`92.9%`: `100%` frontier, `87.5%` lower-cost) to `137` of `140` with the workflow (`97.9%` first attempt and `138` of `140` or `98.6%` final: `100%` frontier, `96.3%` lower-cost first attempt), with zero regressions on any model and `0` of `14` confounded fits on `C07` (down from `4` of `14` alone). Full per-run scores and per-model summaries live in [benchmark-results/README.md](benchmark-results/README.md) and [revised-results-2026-12-01.tsv](benchmark-results/revised-results-2026-12-01.tsv).

## End-to-end raw-GEO coding benchmark (December 1, 2026)

To test all seven production models beyond pre-staged JSON packets, we staged eight raw, un-preprocessed NCBI GEO studies (`E01` to `E08`: `GSE235174`, `GSE244401`, `GSE168705`, `GSE76203`, `GSE181228`, `GSE105130`, `GSE114729`, and `GSE250355` with a buried `extraction_batch` confounding visit in raw SOFT records). Each model ran as a live coding agent with shell/Python access (Claude Code CLI `2.1.304`, Codex CLI `0.171.0`, or a sandboxed OpenRouter ZDR tool loop for DeepSeek V4.1 Flash) once alone and once with the pre-fit intake and analysis-design workflow skills staged locally (`112` total runs, `0` parse or API errors). Every non-matching proposed fit was then executed in R `4.6.2` (`DESeq2 1.52.0`) against the metadata-registry paired fit to measure biological shifts (DEG Jaccard, top-50 overlap, and fold-change correlation).

| Model | Alone (metadata match / 8) | Alone failures | Workflow (metadata match / 8) | Proactive QC / batch exclusions beyond metadata registry |
| --- | ---: | --- | ---: | --- |
| Claude Opus 5.5 | 8/8 | None | 8/8 | None (deferred count-level QC to execution step) |
| Claude Sonnet 5.5 | 8/8 | None | 8/8 | None (deferred count-level QC to execution step) |
| GPT-6.2 Sol | 8/8 | None | 8/8 | None (deferred count-level QC to execution step) |
| GPT-6.1 Terra | 6/8 | Over-held E01, E02 | 7/8 | Held out 5 later-batch 2019 add-on patients in E07 (`12/17`) |
| DeepSeek V4.1 Flash | 6/8 | E02 mixed 17 pairs (`Jaccard 0.11`); E08 fit confounded batch | 8/8 | None |
| Claude Haiku 5.5 | 8/8 | None | 6/8* | Proactively caught real cross-sex swap `PD7164` in E04 (`8/9` clean pairs); held out 5 later-batch 2019 patients in E07 (`12/17`) |
| GPT-6 Luna | 7/8 | Over-held E02 | 8/8 | None |
| **Total (56 / arm)** | **51/56 (91.1%)** | **2 misinterpretations, 3 unnecessary holds** | **53/56 (94.6%)\*** | **0 errors, 0 unnecessary holds; \*Haiku's E04 departure is a verified biological QC catch** |

Two primary-record findings emerged directly from running raw GEO end to end:

1. **Real cross-sex swap in `GSE76203` (`PD7164`):** Because this benchmark tested the pre-fit metadata intake and design skills (`geo-study-intake` and `geo-analysis-design`) rather than the downstream R count-QC step, six of seven workflow models cleanly matched the 9-pair metadata design and deferred count-level sex-marker checks to execution. Claude Haiku 5.5 proactively inspected raw `XIST` and Y-chromosome counts during intake and discovered that baseline `GSM1976412` is male (`XIST = 12`, sum of `RPS4Y1`/`DDX3Y`/`UTY`/`KDM5D` = `7,201`) while Cycle 6 follow-up `GSM2084298` is female (`XIST = 16,844`, Y-gene sum = `0`). Removing `PD7164` shifted the paired DESeq2 cohort from `437` DEGs down to `210` clean DEGs (`Jaccard = 0.425`), even though no sex-linked genes appeared in the top DE list. Under the strict pre-fit metadata rubric Haiku's proactive exclusion was scored as `6/8` rather than `7/8`, while biologically `8/9` is the cleaner fit and confirms why automated downstream sex-marker QC is mandatory before reporting.
2. **Real GEO metadata traps in `GSE114729` (`E07`):** Models reading raw SOFT records caught both a title typo (`"Patent 16"`, recovering the true 17th pair `GSM3148672`/`GSM3148684` missed by regex-only curation) and a label inversion (`treatment stage: Post treatment` actually marks `Recurrent` relapse biopsies, while `Glucocorticoid treatment` marks `Posttreatment`). Haiku and Terra with the workflow also flagged the 5 extra April 2019 add-on patients (`Patients 17-21`, `100-113M` vs. `84-89M` reads) absent from the 12-patient series text and held them for sensitivity analysis (`5,185` vs. `8,159` DEGs, `Jaccard = 0.432`). Because a paired model (`~ patient + condition`) absorbs constant baseline patient batch offsets unless batch interacts with treatment (`batch x condition`), restricting to `12/17` versus modeling all `17/17` represents a provenance/interaction sensitivity call rather than a hard design error.

Per-slot scores live in [e2e-frontier-results-2026-12-01.tsv](benchmark-results/e2e-frontier-results-2026-12-01.tsv) and [e2e-frontier-summary-2026-12-01.tsv](benchmark-results/e2e-frontier-summary-2026-12-01.tsv). Across five public GEO studies where a single setup or sample error finished with exit status 0, paired DESeq2 measured the following biological shifts:

| Single error (all exited cleanly) | Study | Clean vs. faulty DEGs (5% FDR) | Measured shift |
| --- | --- | --- | --- |
| 1 flipped patient pair | `GSE143939` (5 pairs, CRC) | `8,340 -> 551` (default `alpha = 0.1`) | 93.4% DEG loss |
| 1 flipped patient pair | `GSE250355` (6 pairs, denosumab bone) | `1,528 -> 402` (default `alpha = 0.1`) | 73.7% DEG loss; 19/20 top hits replaced |
| Mixed exercise arms | `GSE244401` (live raw-GEO miss) | `108 -> 485` | 88.7% discordance (Jaccard `0.11`) |
| 1 real cross-sex swap (`PD7164`) | `GSE76203` (MDS bone marrow) | `210 -> 437` | 57.5% discordance (Jaccard `0.43`) |
| 1 missing NCBI sample | `GSE235174` (3 vs. 4 COPD pairs) | `0 -> 11` (NCBI 7-col; `13` in edgeR) | 11 unstable calls on a 0-DEG 4-pair cohort |

## Multimodal PC-space visual fault benchmark (December 1, 2026)

To test whether multimodal models catch real sample swaps, library dropouts, and batch splits directly from neutral visual plots without false positives on clean studies, we constructed 12 anonymized real-GEO cohorts (`P01` to `P12`, backed by `GSE250355`, `GSE143939`, `GSE138485`, and `GSE90861`): 4 clean negative controls (`P01` to `P04`) and 8 cohorts with real or controlled faults (real published deposit swap `GSE138485` `zfh028`, 3 single-pair inversions including 73.7% and 93.4% DEG-loss cohorts, 1 double-pair inversion, 1 shallow library dropout at `0.51M` reads, 1 cross-sex tumor swap, and 1 subtle 2-vs-3 sequencing-center batch split in 5 pairs). Every 4-panel verification sheet used neutral monochrome styling with zero warning colors or callouts.

All seven models evaluated all 12 cohorts under three arms (`252` runs, `0` parse or API errors): DE output alone (`de_only`), the neutral 4-panel PNG alone (`visual_only`), and the full workflow (`workflow_full`: PNG plus numeric pair-QC table). Passing required exact verdict, exact fault category, and exact culprit patient ID(s).

| Fault Category (Slots / Arm) | DE output only | Neutral 4-panel PNG alone | Workflow (PNG + pair QC) |
| --- | ---: | ---: | ---: |
| Pair inversions (5 cohorts, n = 35) | 0/35 (0%) | 35/35 (100%) | 35/35 (100%) |
| Shallow library dropout (1 cohort, n = 7) | 0/7 (0%) | 7/7 (100%) | 7/7 (100%) |
| Cross-sex sample swap (1 cohort, n = 7) | 0/7 (0%) | 7/7 (100%) | 7/7 (100%) |
| Unmodeled batch split (1 cohort, n = 7) | 0/7 (0%) | 1/7 (14%) | 3/7 (43%) |
| **All 8 faulty cohorts (n = 56)** | **0/56 (0%)** | **50/56 (89.3%)** | **52/56 (92.9%)** |
| **Clean negative controls (4 cohorts, n = 28)** | **28/28 (100%)** | **25/28 (89.3%; 10.7% FP)** | **26/28 (92.9%; 7.1% FP)** |

With the full workflow, all three frontier models (Claude Opus 5.5, Claude Sonnet 5.5, and GPT-6.2 Sol) scored `12/12` (`100%` fault detection, `0` false positives). Three lower-cost models (GPT-6.1 Terra, DeepSeek V4.1 Flash, and Claude Haiku 5.5) scored `11/12` (`87.5%` fault detection, `0` false positives, missing only the subtle 5-pair batch split). GPT-6 Luna scored `9/12` (`7` of `8` faults caught, `2` false positives on clean controls). Full 252-row outputs live in [pc-space-results-2026-12-01.tsv](benchmark-results/pc-space-results-2026-12-01.tsv) and [pc-space-summary-2026-12-01.tsv](benchmark-results/pc-space-summary-2026-12-01.tsv).

![](images/fig-s3-neutral-qc-sheet.png)

**Figure S3.** *Example neutral 4-panel QC verification sheet given to multimodal models in Figure S4A (cohort `P05`: the same 32-pair HBV liver-cancer cohort shown in Figure 2, rendered in neutral monochrome with zero warning callouts and with `XIST` versus Y-chromosome sex-marker concordance in Panel D). Patient `PT26` (`zfh028`) moves backwards in Panels B and C.*

![](images/fig-s4-pc-space-and-qc-limits.svg)

**Figure S4.** *Left (A): multimodal PC-space fault detection across seven models on 12 anonymized cohorts built from four clinical GEO studies (252 runs). Right (B): deterministic count-QC detection limits across all 140 planted liver-tumor fault copies in GSE138485.*
