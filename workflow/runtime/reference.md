# Runtime reference

## Install once

| Dependency | Version |
|---|---|
| Python | 3.11 or newer, standard library only |
| R | 4.6.x (4.6.0 pinned in `renv.lock`; verified on 4.6.2) |
| Quarto | 1.11.7 |
| R packages | Restored from [renv.lock](renv.lock), including DESeq2 1.52.0, edgeR 4.10.1 and limma 3.68.4 |

Install [R](https://cran.r-project.org/) and [Quarto](https://quarto.org/docs/download/) for your platform. In a terminal opened here, check that the executables are available and restore this project’s library.

```sh
Rscript --version
quarto --version
Rscript --vanilla setup.R
```

The package restore needs internet access and can take several minutes. R may need its platform’s compiler tools when a pinned binary is unavailable.

- **macOS:** Use the R and Quarto builds for your machine. For source packages, install Apple Command Line Tools and any compiler required by the [CRAN macOS toolchain](https://mac.r-project.org/tools/).
- **Windows:** Use PowerShell and replace `python3` with `py -3` in these examples. Put R’s `bin` directory on PATH if PowerShell cannot find `Rscript`. Install [Rtools for your R version](https://cran.r-project.org/bin/windows/Rtools/) if R needs to build a package from source. Start a fresh terminal after installing Quarto.
- **Linux:** Install R and Quarto for your distribution and the compiler dependencies needed by the R packages.

Setup writes to `.r-library` in this folder. Fits check the pinned package versions, disable personal R startup files and pass a limited environment to R and Quarto. Evidence fetching and dependency restore use the network. The analysis and report use staged files. Keep the assistant in its project sandbox, and use a disposable VM or container when you need operating-system isolation.

## Run a known example

From the workflow directory:

```sh
python3 geo.py prepare GSE184752 --question "Compare Cycle 4 Day 1 minus Screening within patient." --out geo-run
python3 geo.py stage-author geo-run --plan example-author-plan.json
python3 geo.py review geo-run --plan example-author-plan.json --save-preview geo-run/preview.json --format markdown
# Read and approve the preview before running this command.
python3 geo.py run geo-run --plan example-author-plan.json --approved-preview geo-run/preview.json --slides
```

The authors’ OmicSoft matrix recovers a Screening biopsy and raises the eligible cohort from six to seven complete pairs. The report compares both cohorts using edgeR on the same 27,042 genes and shows the patient-level changes for the seven previously tracked genes. Both fits yielded zero genes at 5% false discovery rate. The trial paper used eight OmicSoft-processed pairs for a pathway analysis. [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184752) · [Trial paper](https://pubmed.ncbi.nlm.nih.gov/34615725/)

To reproduce the original six-pair NCBI/DESeq2 fit, preview and run `example-plan.json` in a fresh prepared directory. Every fit with plottable genes records their within-pair expression changes. When the full fit has hits and enough pairs remain, the workflow refits after dropping each pair in turn and tracks those hits. The report gives the reason when refits are skipped.

The same commands work with another accession and a reviewed plan for its own comparison. Look for the study paper even if GEO lists no citation. Check its Methods, tables and supplements, then record which sources you could check and whether you could match patient or sample metadata. The preview, final report and audit show this review. See the plan reference in the geo-analysis-design skill for the fit and hold formats. To add reviewed fields from a paper or supplement, make a tab-separated file with `sample`, `source`, and one or more new annotation columns. Each row needs its GSM accession and the public URL supporting the annotations.

```sh
python3 geo.py annotate geo-run reviewed-annotations.tsv
```

For a question that requires the same biopsy site at both visits, pass `--same-within-pair tissue` when staging the study, using the field name from the study’s metadata. That requirement is applied to the fit independently of the model’s proposal.

## Use an author count file in another study

`prepare` lists GEO supplements that look like count tables under `author_count_candidates` in `study.json`. The full supplement list is also available there. Check the paper and deposit to establish the quantification units. A reviewed plan can select a gene-by-sample CSV, TSV, or tab- or space-delimited TXT file, optionally gzipped, directly from the same series’ GEO supplements. The [example author plan](example-author-plan.json) shows the fields.

- Set `units` to `raw_counts` or `estimated_counts`. TPM, FPKM, and transformed matrices need a different route.
- Set `gene_id_column` to the exact header, or an empty string for an unnamed ID column. `gene_symbol_column` is optional.
- Use GSM accessions as sample headers, or supply the exact GEO fields in `sample_key` and a `key_separator` if needed. For OmicSoft the column combines the patient and specimen IDs with an underscore.
- Set `sample_columns` to the first and last sample column numbers, starting at one, when the deposit has several assay blocks or extra annotations. Use `exclude_gene_ids` to record any unresolved identifiers and the reason for each exclusion. The audit records the exact rows removed.
- For a `source_review` with author counts, use the SHA-256 of the deposited file or the staged author matrix. Notes bound to the NCBI file are labeled as reference notes.
- Run `python3 geo.py inspect-author <run-dir> --plan <plan.json>` to see the full header, GEO matches for each selected column, count issues and source SHA-256. Pin the inspected SHA-256 in `author_counts.sha256` and rerun the check after any corrections.
- To revise the crosswalk, run `python3 geo.py annotate <run-dir> <replacement.tsv> --out <new-run-dir>`. The new directory carries forward the verified GEO inputs and uses the replacement TSV. The old run preserves its annotations, preview, and report. Review a new preview before fitting the revised cohort.
- Run `stage-author` after inspection and before `run`. The importer applies the same checks, records the source hashes, and requires a unique GEO match for each selected column.

When the author cohort contains every eligible NCBI pair plus additional complete pairs, the workflow fits both cohorts from the author matrix using the same genes. An optional `pair_addition_genes` list tracks up to 12 reviewed gene IDs. Otherwise the plot follows the seven highest-ranked genes by unadjusted p-value in the original-pair fit. The summary's `median_absolute_log2_fold_change_difference` is the median of the absolute per-gene differences between the two fits. The signed effects for both fits are in `pair-addition.tsv`.

## Check sensitivity to the statistical method

The preview records the primary method and its reason. By default it uses DESeq2
for NCBI counts and edgeR for reviewed author counts. A plan can set
`method_choice` with a `primary` of `DESeq2` or `edgeR` and a `reason` set before
fitting. Documented fractional counts use edgeR in this workflow, without rounding.

On integer counts the report has DESeq2 Wald, edgeR robust quasi-likelihood and
limma-voom fits on the same samples, paired contrast and input genes.
Limma uses TMM normalization, zero-aware voom precision weights and robust
empirical Bayes moderation. The report shows native 5% FDR tallies and tallies
after Benjamini-Hochberg correction on the genes tested by all three. The audit's
`method-results.tsv` contains signed effects, P-values and both FDR measures.
The pair-omission reruns follow the approved primary method. Read disagreement
as sensitivity to method choice within the cohort.

With only a few pairs, read all three fits before trusting a list of
discoveries. In our 19 November calibration on same-condition comparisons,
which should find nothing, DESeq2 called at least one gene in 21 of 40
comparisons with three pairs and 12 of 40 with six. edgeR did so in 7 and 3,
and limma-voom in 4 and 2.
[Statistical method sensitivity](../../whitepaper/technical-supplement.md#statistical-method-sensitivity-in-clinical-cohorts)

## Follow pair sensitivity

When the primary fit qualifies for leave-one-pair-out analysis, `run` writes a preliminary Quarto report and then processes every eligible omission. Open that report while the refits run. Its audit download records the pending state at render time. The live `refit-status.tsv` in the run folder lists each pair’s status, elapsed seconds, and any error. The audit links every attempt to the detected R platform and numerical libraries in `runtime.json`.

Use `--sensitivity-workers N` with `run` to select one to eight concurrent refits. The default is one. Each refit applies the same filter, normalization and test to the remaining pairs. A completed run updates the report and download with all available results. A failed refit is listed in the report and the sensitivity analysis stays incomplete.

To stop after the preliminary report, use `run --preliminary-only`. Resume pending or failed refits from that same run folder with the command below. Keep the original workflow files, R environment and the entire run folder, including its `.sensitivity` directory.

```sh
python3 geo.py sensitivity geo-run --sensitivity-workers 4
```

## Read the worked example

Every fit or hold writes `report/worked-example/index.html` and `index.md` from
the saved run data. Open the HTML for the responsive charts. Keep the
`worked-example` folder together so its Markdown, plots and result links work
offline. The full Quarto audit is still at `report/report.html`. When
sensitivity finishes, the workflow updates both versions of the worked example.

The summary starts with the result, the comparison and the limits of the saved
run. The linked record gives the model, counts, QC and refit checks. A hold
explains why there is no estimate. When Matplotlib is installed, fit exports
also include a volcano plot. Each direction labels up to two genes that met
5% FDR, ordered by adjusted p-value and then absolute fold change. Runs
with zero discoveries link the volcano and selected-gene plots as
exploratory figures.

To add exploratory pathways for a human DESeq2 run using NCBI Gene IDs,
install `gseapy==1.3.1` and pass `--hallmark-gmt PATH` to `run`. Use the
[human Hallmark Entrez GMT for MSigDB 2026.2.Hs](https://docs.gsea-msigdb.org/MSigDB/Release_Notes/MSigDB_2026.2.Hs/).
The workflow verifies the collection checksum, retains a private copy beside
the fit for resume, and exports only the enrichment results and settings.
It ranks genes by the signed Wald statistic with ties broken by numeric gene
ID. Complete saved refits are checked and analyzed with the same settings.
The report only claims sensitivity across all omissions when the saved pathway
results support it. This is an exploratory analysis of the run's own cohort.

Rebuild the worked example for a saved fit or hold without refitting:

```sh
python3 geo.py export geo-run/report --out worked-example
```

For archived fits, `export` also accepts `--hallmark-gmt`, `--display-labels
NUMERATOR DENOMINATOR`, and a JSON file with `--publication-review` using the
same fields as an analysis plan. The report identifies a review added at export
as follow-up. `--pca-preview` can attach an existing standalone PCA HTML from
that same fit. To make a separate, larger volcano plot with up to two extra
significant genes, repeat `--volcano-label-gene GENE_ID` on `export`.
Archived pathway refits need access to `Rscript` to read the
verified R checkpoints. The archive itself is read-only during export.

For a study-specific interpretation, pass `--figure-notes notes.json` when
exporting a saved fit. Use one or two sentences on what the figure suggests
and what the data leave open. Supply either or both keys, with optional
sources:

```json
{
  "pathways": {
    "text": "A short interpretation checked against the fitted result.",
    "sources": [{"label": "Gene-set definition", "url": "https://example.org/source"}]
  },
  "volcano": {"text": "A short interpretation of the labeled genes."}
}
```

The export places each note under its figure in HTML and Markdown when the
figure is present, and stores the supplied notes in `run-record.json` beside
the result checksum.

## Check the report

The runner prints the path to `report.html` and `analysis-tables.zip` for both fits and holds. For fits, the runner also prints genes modeled, genes with adjusted p-values, and calls at 5% FDR for each completed method. Use `python3 geo.py recap <analysis-tables.zip>` to recover the table from a saved audit.

| File | What to inspect |
|---|---|
| `report.html` and `report.qmd` | Study and sample decisions, count QC and PCA, then the paired fit and heat map |
| `slides.html` and `slides.qmd` | Compact Quarto deck when requested |
| `analysis-tables.zip` | All audit tables and run metadata, also downloadable from the HTML report |
| `plan.json`, `cohort.json` and `samples.tsv` | Exact pairs, every sample decision, source locators and input hashes |
| `checks.tsv`, `sample-qc.tsv`, `pca.tsv` and `pca-pairs.tsv` | Eligibility, count-level sample QC, PCA coordinates and linked-sample distances |
| `results.tsv`, `candidates.tsv` and `heatmap.tsv` | All tested genes, the displayed ranking, and the plotted matrix |
| `heatmap-labels.tsv` | Displayed gene symbols, stable matrix IDs and annotation source |
| `pair-effects.tsv` | Within-pair changes for the genes in the heat map |
| `refit-status.tsv` | One row per planned omission with its status, elapsed seconds and any error |
| `pair-sensitivity.tsv` | Full-fit and refit effects and adjusted p-values for tracked genes, when the sensitivity check runs |
| `pair-addition.tsv`, `pair-addition-samples.tsv`, and `pair-addition-expression.tsv` | Same-source fit comparison, original and added samples, and values behind the patient-level plot |
| `method-results.tsv` | Signed effects, p-values, and native and shared-test FDR for all three methods on integer counts |
| `method-comparison.tsv` | The DESeq2 and edgeR comparison, including per-gene agreement at 5% FDR |
| `environment.txt` and `runtime.json` | R session, packages, OS, platform, BLAS and LAPACK |
| `refit-attempts.jsonl` | Each started, interrupted, completed or failed attempt and the runtime record it used |

The PCA connects samples from the same patient or donor and shows the variance explained by each axis. It uses the most variable genes before fitting, with no gene selection based on condition. The paired fit estimates within-unit change even when the labels overlap in PCA. The heat map shows row-standardized log-normalized expression for genes ranked on this cohort. Where available, labels use the author’s symbols or an NCBI Gene mapping retained with the staged evidence. A missing mapping leaves the original matrix ID visible. Independent data are needed to evaluate whether they predict response.

Keep the run folder, workflow version and plan together. To repeat the fit, reuse the saved evidence in a fresh run directory and pass the saved approval with the same plan. The report and slides use the checked output tables. On a different architecture, expect small numerical differences even with the same package versions.

## Which GEO studies fit in the bundled runner?

The bundled `geo.py run` path fits two-condition comparisons with at least three complete biological pairs and a usable human or mouse bulk RNA-seq count matrix (`~ unit + group`). Array, single-cell or single-nucleus, spatial, targeted and mixed assay records receive a bundled-runner hold with next steps to route to an assay-appropriate method; they are not blocked from analysis when an appropriate external method is available. The bundled unadjusted runner also holds on unresolved sample identities, ambiguous replicates, changes in a declared nuisance field within a pair, and missing inputs. For supported external paired analyses (such as normalized microarrays with `limma`, library-level summed technical lanes, or batch-adjusted models when `comparison.nuisance_identifiability.estimable` is true), use `geo.py review-pairs` to export the verified cohort and metadata.

`prepare` records the generated NCBI count lookup and the author deposit inventory. It inspects text prefixes where possible and preserves the limits of each inspection. `review` records the donor and both observed conditions for every verified pair. If the plan names a pair list, both samples and the full eligible roster must match before a fit can proceed.

Use `--format markdown` for the shareable pair table and `--save-preview FILE`
to save the same checked cohort as JSON. Use a fresh filename when re-reviewing
a plan. After approval, pass that file to `run --approved-preview FILE`. The
runner requires approval for a fit and checks it against the current plan and
staged inputs. Existing callers can pass an approved ID with `--approved-review`.
A hold report can render without fit approval.

The preview shows the publication review and any sequencing QC recorded in the plan. The runner uses the supplied matrix for count QC during the run. The report shows those checks alongside the sequencing evidence and its gaps. See the quality guide in the geo-study-intake skill and the plan reference in the geo-analysis-design skill.

The project comes from [Orchestrated Biosciences](https://orchestrated.bio/). The accompanying white paper explains the study benchmark, reproducibility checks and where the workflow still needs review.
