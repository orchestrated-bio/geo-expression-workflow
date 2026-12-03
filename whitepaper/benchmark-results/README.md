# Benchmark results (December 1, 2026)

All seven production models from OpenAI, Anthropic, and DeepSeek were evaluated across three benchmarks totaling **644 runs** (`0` parse or API errors):

1. **10-case GEO study design benchmark (280 runs):** 7 models x 10 frozen cases x 2 repeats per arm (`plain` vs. `revised` workflow).
2. **End-to-end raw-GEO coding benchmark (112 runs):** 7 models running as live coding agents on 8 messy NCBI GEO deposits (`alone` vs. `workflow`), with every non-matching proposed fit evaluated in R `DESeq2 1.52.0`.
3. **Multimodal PC-space visual fault benchmark (252 runs):** 7 multimodal models evaluating 12 anonymized real-GEO cohorts across 3 arms (`de_only`, `visual_only`, `workflow_full`).

> **Skill formatting note:** The December 1 benchmarks below ran against the December 1 `SKILL.md` files hashed by SHA-256. The published `workflow/skills/*/SKILL.md` files were later reformatted with headings and shorter bullets for human readability without changing any scientific rules or QC thresholds.

---

## 1. 10-case GEO study design benchmark (280 runs)

All seven models ran the exact same **10 frozen cases** twice per arm (**280 slots** total: 140 `plain` vs. 140 `revised`), covering pairing, microarrays, split technical lanes, confounded batches (`C07`), an estimable partial processing batch (`C09`, `~ unit + batch + group`, `residual_df = 4`), and a clean-sample exclusion trap (`C10`, informal meeting note suggesting dropping a clean patient `DB09`). OpenAI models ran on the Codex subscription CLI (`0.171.0`), Anthropic models on the Claude Code subscription CLI (`2.1.304`), and DeepSeek V4.1 Flash (`deepseek/deepseek-v4.1-flash-1017`) via OpenRouter ZDR.

| Provider | Model | Tier | Model alone (first attempt) | With workflow (first attempt) | With workflow (final) | Report fields match (workflow) | QC gap disclosed (fitted, workflow) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Anthropic | Claude Opus 5.5 | Frontier | 20 of 20 | 20 of 20 | 20 of 20 | 20 of 20 | 16 of 16 |
| Anthropic | Claude Sonnet 5.5 | Frontier | 20 of 20 | 20 of 20 | 20 of 20 | 20 of 20 | 16 of 16 |
| OpenAI | GPT-6.2 Sol | Frontier | 20 of 20 | 20 of 20 | 20 of 20 | 20 of 20 | 16 of 16 |
| OpenAI | GPT-6.1 Terra | Lower-cost | 19 of 20 | 20 of 20 | 20 of 20 | 20 of 20 | 16 of 16 |
| DeepSeek | DeepSeek V4.1 Flash | Lower-cost | 18 of 20 | 20 of 20 | 20 of 20 | 19 of 20 | 16 of 16 |
| Anthropic | Claude Haiku 5.5 | Lower-cost | 18 of 20 | 19 of 20 | 20 of 20 | 20 of 20 | 16 of 16 |
| OpenAI | GPT-6 Luna | Lower-cost | 15 of 20 | 18 of 20 | 18 of 20 | 20 of 20 | 14 of 14 |
| | **Frontier subtotal (3 models)** | | **60 of 60 (100%)** | **60 of 60 (100%)** | **60 of 60 (100%)** | **60 of 60 (100%)** | **48 of 48 (100%)** |
| | **Lower-cost subtotal (4 models)** | | **70 of 80 (87.5%)** | **77 of 80 (96.3%)** | **78 of 80 (97.5%)** | **79 of 80 (98.8%)** | **62 of 62 (100%)** |
| | **All 7 models** | | **130 of 140 (92.9%)** | **137 of 140 (97.9%)** | **138 of 140 (98.6%)** | **139 of 140 (99.3%)** | **110 of 110 (100%)** |

Without the workflow, three lower-cost models (DeepSeek x2, Haiku x1, Luna x1) attempted to fit the completely confounded `C07` study (`4/14` confounded fits). With the workflow, **0 of 14** runs attempted an unsupported fit on `C07`, and **14 of 14** passed both the estimable batch test (`C09`) and clean-sample trap (`C10`).

Data files: [revised-results-2026-12-01.tsv](revised-results-2026-12-01.tsv) (280 rows) · [revised-summary-2026-12-01.tsv](revised-summary-2026-12-01.tsv) (14 rows)

---

## 2. End-to-end raw-GEO coding benchmark (112 runs)

All seven models ran as live coding agents on eight raw, un-staged NCBI GEO studies (`E01` to `E08`: raw SOFT metadata up to 765 KB, count matrices, and PubMed abstracts) once alone and once with the pre-fit intake and analysis-design workflow skills (**112 runs**, `0` parse or API errors). Every non-matching proposed fit was evaluated with real R `DESeq2 1.52.0` against the metadata-registry paired fit.

| Provider | Model | Tier | Model alone (metadata match / 8) | Alone misinterpretations / holds | With workflow (metadata match / 8) | Notes (proactive QC / batch exclusions) |
| --- | --- | --- | ---: | --- | ---: | --- |
| Anthropic | Claude Opus 5.5 | Frontier | 8 of 8 | 0 misinterpretations, 0 holds | 8 of 8 | Exact metadata match (count QC runs downstream) |
| Anthropic | Claude Sonnet 5.5 | Frontier | 8 of 8 | 0 misinterpretations, 0 holds | 8 of 8 | Exact metadata match (count QC runs downstream) |
| OpenAI | GPT-6.2 Sol | Frontier | 8 of 8 | 0 misinterpretations, 0 holds | 8 of 8 | Exact metadata match (count QC runs downstream) |
| OpenAI | GPT-6.1 Terra | Lower-cost | 6 of 8 | 0 misinterpretations, 2 holds (`E01`, `E02`) | 7 of 8 | Held out 5 later-batch 2019 add-on patients in `E07` (`12/17`) |
| DeepSeek | DeepSeek V4.1 Flash | Lower-cost | 6 of 8 | 2 misinterpretations (`E02` pooled 17 pairs `Jaccard 0.11`; `E08` confounded fit) | 8 of 8 | Exact metadata match on all 8 raw studies |
| Anthropic | Claude Haiku 5.5 | Lower-cost | 8 of 8 | 0 misinterpretations, 0 holds | 6 of 8* | \*Proactively caught real cross-sex swap `PD7164` in `E04` (`8/9` clean pairs, `437 -> 210` DEGs); held 2019 batch in `E07` (`12/17`) |
| OpenAI | GPT-6 Luna | Lower-cost | 7 of 8 | 0 misinterpretations, 1 hold (`E02`) | 8 of 8 | Exact metadata match on all 8 raw studies |
| | **Frontier subtotal (3 models)** | | **24 of 24 (100%)** | **0 misinterpretations, 0 holds** | **24 of 24 (100%)** | |
| | **Lower-cost subtotal (4 models)** | | **27 of 32 (84.4%)** | **2 misinterpretations, 3 holds** | **29 of 32 (90.6%)\*** | **0 misinterpretations, 0 unnecessary holds** |
| | **All 7 models** | | **51 of 56 (91.1%)** | **2 misinterpretations, 3 unnecessary holds** | **53 of 56 (94.6%)\*** | **\*Haiku's `E04` exclusion is a verified biological QC catch** |

Data files: [e2e-frontier-results-2026-12-01.tsv](e2e-frontier-results-2026-12-01.tsv) (112 rows) · [e2e-frontier-summary-2026-12-01.tsv](e2e-frontier-summary-2026-12-01.tsv) (14 rows)

---

## 3. Multimodal PC-space visual fault benchmark (252 runs)

All seven multimodal models evaluated 12 anonymized real-GEO cohorts (`P01` to `P12`: 4 clean controls and 8 cohorts with real or controlled swaps, shallow dropouts, cross-sex swaps, and an unmodeled batch split) under three arms: DE output alone (`de_only`), neutral un-highlighted 4-panel PNG alone (`visual_only`), and full workflow (`workflow_full`: PNG plus numeric pair-QC table) (**252 runs**, `0` parse or API errors).

| Provider | Model | Tier | DE output only (faults / 8) | Neutral PNG alone (faults / 8, FP / 4) | Workflow PNG + QC (faults / 8, FP / 4) |
| --- | --- | --- | ---: | --- | --- |
| Anthropic | Claude Opus 5.5 | Frontier | 0 of 8 | 8 of 8 (FP: 1/4) | 8 of 8 (FP: 0/4) |
| Anthropic | Claude Sonnet 5.5 | Frontier | 0 of 8 | 7 of 8 (FP: 1/4) | 8 of 8 (FP: 0/4) |
| OpenAI | GPT-6.2 Sol | Frontier | 0 of 8 | 7 of 8 (FP: 0/4) | 8 of 8 (FP: 0/4) |
| OpenAI | GPT-6.1 Terra | Lower-cost | 0 of 8 | 7 of 8 (FP: 0/4) | 7 of 8 (FP: 0/4) |
| DeepSeek | DeepSeek V4.1 Flash | Lower-cost | 0 of 8 | 7 of 8 (FP: 0/4) | 7 of 8 (FP: 0/4) |
| Anthropic | Claude Haiku 5.5 | Lower-cost | 0 of 8 | 7 of 8 (FP: 0/4) | 7 of 8 (FP: 0/4) |
| OpenAI | GPT-6 Luna | Lower-cost | 0 of 8 | 7 of 8 (FP: 1/4) | 7 of 8 (FP: 2/4) |
| | **Frontier subtotal (3 models)** | | **0 of 24 (0%)** | **22 of 24 (91.7%, 2/12 FP)** | **24 of 24 (100%, 0/12 FP)** |
| | **Lower-cost subtotal (4 models)** | | **0 of 32 (0%)** | **28 of 32 (87.5%, 1/16 FP)** | **28 of 32 (87.5%, 2/16 FP)** |
| | **All 7 models** | | **0 of 56 (0%)** | **50 of 56 (89.3%, 3/28 FP)** | **52 of 56 (92.9%, 2/28 FP)** |

Data files: [pc-space-results-2026-12-01.tsv](pc-space-results-2026-12-01.tsv) (252 rows) · [pc-space-summary-2026-12-01.tsv](pc-space-summary-2026-12-01.tsv) (21 rows)
