#!/usr/bin/env Rscript
# Reproducible paired RNA-seq analysis for GSE138485 (32 HBV-HCC vs. matched adjacent liver pairs).
# Usage: Rscript worked-examples/GSE138485/analyze_gse138485.R <counts.tsv.gz> <gsm_brief.txt> <out_dir>

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(msigdbr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: Rscript analyze_gse138485.R <GSE138485_raw_counts_GRCh38.p13_NCBI.tsv.gz> <GSE138485_gsm.txt> <out_dir>")
}
script_flag <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(script_flag)) dirname(normalizePath(sub("^--file=", "", script_flag[[1L]]))) else getwd()
qc_helper <- file.path(script_dir, "..", "..", "workflow", "runtime", "qc.R")
if (file.exists(qc_helper)) source(qc_helper)

counts_path <- normalizePath(args[[1L]], mustWork = TRUE)
gsm_path <- normalizePath(args[[2L]], mustWork = TRUE)
out_dir <- args[[3L]]
tables_dir <- file.path(out_dir, "tables")
figures_dir <- file.path(out_dir, "figures")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Parse GEO brief metadata for patient isolate, tumor/adjacent role, stated sex, and age
gsm_lines <- readLines(gsm_path, warn = FALSE)
gsm_meta <- list()
cur <- NULL
for (ln in gsm_lines) {
  if (startsWith(ln, "^SAMPLE = ")) {
    if (!is.null(cur)) gsm_meta[[cur$sample]] <- cur
    cur <- list(sample = sub("^\\^SAMPLE = ", "", ln), title = "", isolate = "", sex = "", age = "")
  } else if (!is.null(cur)) {
    if (startsWith(ln, "!Sample_title = ")) cur$title <- sub("^!Sample_title = ", "", ln)
    if (startsWith(ln, "!Sample_characteristics_ch1 = isolate: ")) cur$isolate <- sub("^!Sample_characteristics_ch1 = isolate: ", "", ln)
    if (startsWith(ln, "!Sample_characteristics_ch1 = Sex: ")) cur$sex <- sub("^!Sample_characteristics_ch1 = Sex: ", "", ln)
    if (startsWith(ln, "!Sample_characteristics_ch1 = age: ")) cur$age <- sub("^!Sample_characteristics_ch1 = age: ", "", ln)
  }
}
if (!is.null(cur)) gsm_meta[[cur$sample]] <- cur
m <- do.call(rbind, lapply(gsm_meta, as.data.frame, stringsAsFactors = FALSE))
m$unit <- sub("(AP|A)$", "", m$isolate)
m$role <- ifelse(grepl("AP$", m$isolate), "denominator",
          ifelse(grepl("A$", m$isolate), "numerator", NA_character_))
m$condition <- ifelse(m$role == "numerator", "tumor", "normal")
stopifnot(nrow(m) == 64L, !any(is.na(m$role)))
m <- m[order(m$unit, factor(m$role, levels = c("denominator", "numerator"))), ]
rownames(m) <- m$sample

# 2. Load raw NCBI counts and compute sample QC + rRNA + sex markers
raw <- read.delim(gzfile(counts_path), check.names = FALSE)
mat <- as.matrix(raw[, m$sample, drop = FALSE])
rownames(mat) <- as.character(raw[[1L]])
storage.mode(mat) <- "integer"

selected <- data.frame(
  sample = m$sample, label = m$condition, unit = m$unit, group = m$role,
  stringsAsFactors = FALSE
)
qc <- compute_sample_qc_metrics(mat, selected)
qc$condition <- m$condition
qc$stated_sex <- m$sex
qc$age <- m$age
write.table(qc, file.path(tables_dir, "sample-qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 3. Filter (total count >= 10) and run paired DESeq2 (~ unit + group)
counts <- mat[rowSums(mat) >= 10L, , drop = FALSE]
meta <- data.frame(
  unit = factor(m$unit),
  group = factor(m$role, levels = c("denominator", "numerator")),
  row.names = m$sample
)
dds <- DESeq(DESeqDataSetFromMatrix(counts, meta, ~ unit + group), quiet = TRUE, parallel = FALSE)
res_d <- as.data.frame(results(dds, contrast = c("group", "numerator", "denominator"), alpha = 0.05))

# 4. VST top-500-gene PCA, per-pair consistency check, and neutral 4-panel QC sheet
expr <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = TRUE))
top500 <- head(order(apply(expr, 1, var), decreasing = TRUE), 500L)
pca <- prcomp(t(expr[top500, , drop = FALSE]), rank. = 2L)
explained <- 100 * pca$sdev[1:2]^2 / sum(pca$sdev^2)
pca_df <- data.frame(
  sample = rownames(pca$x), unit = as.character(meta$unit),
  role = as.character(meta$group), condition = m$condition,
  PC1 = pca$x[, 1], PC2 = pca$x[, 2], stringsAsFactors = FALSE
)
if (mean(pca_df$PC1[pca_df$role == "numerator"]) < mean(pca_df$PC1[pca_df$role == "denominator"])) {
  pca_df$PC1 <- -pca_df$PC1
}
write.table(pca_df, file.path(tables_dir, "pca.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pair_qc <- compute_pair_qc_metrics(expr, pca_df, qc, selected)
pair_qc <- pair_qc[order(pair_qc$pair_corr_top500), ]
write.table(pair_qc, file.path(tables_dir, "pair-qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
qc_flags <- summarize_qc_flags(qc, pair_qc)

plot_neutral_qc_sheet(
  qc, pca_df, pair_qc, explained,
  file.path(figures_dir, "qc-sheet.png"),
  study_title = "GSE138485 · Neutral 4-panel QC verification sheet",
  role_labels = c(denominator = "Adjacent liver", numerator = "HBV-HCC tumor")
)

# Paired PCA figure (all 32 pair connectors drawn)
seg_pca <- merge(
  pca_df[pca_df$role == "denominator", c("unit", "PC1", "PC2")],
  pca_df[pca_df$role == "numerator", c("unit", "PC1", "PC2")],
  by = "unit", suffixes = c("_den", "_num")
)
pca_df$cond_lbl <- factor(ifelse(pca_df$role == "denominator", "Adjacent liver", "HBV-HCC tumor"),
                          levels = c("Adjacent liver", "HBV-HCC tumor"))
p_pca <- ggplot(pca_df, aes(PC1, PC2)) +
  geom_segment(data = seg_pca, aes(x = PC1_den, y = PC2_den, xend = PC1_num, yend = PC2_num),
               color = "#9aa5a0", linewidth = 0.42, alpha = 0.72, inherit.aes = FALSE) +
  geom_point(aes(color = cond_lbl, shape = cond_lbl), size = 2.7) +
  scale_color_manual(values = c("Adjacent liver" = "#186692", "HBV-HCC tumor" = "#a1451e")) +
  scale_shape_manual(values = c("Adjacent liver" = 16L, "HBV-HCC tumor" = 17L)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", legend.title = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "#9aa5a0", linewidth = 0.4),
        plot.background = element_rect(fill = "white", color = NA)) +
  labs(x = sprintf("PC1 (%.1f%% variance)", explained[1]),
       y = sprintf("PC2 (%.1f%% variance)", explained[2]))
ggsave(file.path(figures_dir, "pca.png"), p_pca, width = 7.4, height = 4.6, dpi = 180, bg = "white")

# 5. Three-method sensitivity panel (DESeq2, edgeR, limma-voom)
y_dge <- edgeR::normLibSizes(edgeR::DGEList(counts))
design <- model.matrix(~ unit + group, meta)
res_e <- edgeR::topTags(edgeR::glmQLFTest(edgeR::glmQLFit(y_dge, design, robust = TRUE, legacy = FALSE),
                                          coef = "groupnumerator"), n = Inf, sort.by = "none")$table
res_v <- limma::topTable(limma::eBayes(edgeR::voomLmFit(y_dge, design, keep.EList = FALSE), robust = TRUE),
                         coef = "groupnumerator", number = Inf, sort.by = "none")

symbols <- unname(suppressMessages(mapIds(org.Hs.eg.db, keys = rownames(res_d),
                                          column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")))
symbols[is.na(symbols)] <- ""

gz1 <- gzfile(file.path(tables_dir, "results.tsv.gz"), "w")
write.table(data.frame(gene_id = rownames(res_d), symbol = symbols, res_d, stringsAsFactors = FALSE),
            gz1, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz1)

gz2 <- gzfile(file.path(tables_dir, "method-results.tsv.gz"), "w")
write.table(data.frame(
  gene_id = rownames(res_d),
  deseq2_log2_fold_change = res_d$log2FoldChange, deseq2_pvalue = res_d$pvalue, deseq2_fdr = res_d$padj,
  edger_log2_fold_change = res_e$logFC, edger_pvalue = res_e$PValue, edger_fdr = res_e$FDR,
  limma_voom_log2_fold_change = res_v$logFC, limma_voom_pvalue = res_v$P.Value, limma_voom_fdr = res_v$adj.P.Val,
  stringsAsFactors = FALSE
), gz2, sep = "\t", quote = FALSE, row.names = FALSE)
close(gz2)

# 6. 31-pair sensitivity fit excluding zfh028 + Hallmark GSEA (MSigDB H, ranked by DESeq2 Wald stat)
keep31 <- meta$unit != "zfh028"
counts31 <- mat[, keep31, drop = FALSE]
counts31 <- counts31[rowSums(counts31) >= 10L, , drop = FALSE]
res31 <- as.data.frame(results(DESeq(DESeqDataSetFromMatrix(counts31, droplevels(meta[keep31, ]), ~ unit + group),
                                     quiet = TRUE, parallel = FALSE),
                               contrast = c("group", "numerator", "denominator"), alpha = 0.05))

hm_df <- msigdbr(species = "Homo sapiens", collection = "H")
hm_sets <- lapply(split(as.character(hm_df$ncbi_gene), hm_df$gs_name), unique)
run_fgsea <- function(tbl, label) {
  ok <- is.finite(tbl$stat)
  rk <- tbl$stat[ok]; names(rk) <- rownames(tbl)[ok]
  rk <- rk[order(-rk, as.numeric(names(rk)))]
  set.seed(20261123)
  fg <- fgseaMultilevel(pathways = hm_sets, stats = rk, minSize = 15, maxSize = 500, eps = 1e-30)
  fg <- fg[order(fg$padj, -abs(fg$NES)), ]
  data.frame(analysis = label, gene_set = fg$pathway, enrichment_score = fg$ES,
             normalized_enrichment_score = fg$NES, permutation_p_value = fg$pval,
             fdr_q_value = fg$padj, genes_matched = fg$size, stringsAsFactors = FALSE)
}
write.table(rbind(run_fgsea(res_d, "Full fit (32 pairs)"), run_fgsea(res31, "Excluding zfh028 (31 pairs)")),
            file.path(tables_dir, "hallmark-results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

d_hit <- is.finite(res_d$padj) & res_d$padj <= 0.05
e_hit <- is.finite(res_e$FDR) & res_e$FDR <= 0.05
v_hit <- is.finite(res_v$adj.P.Val) & res_v$adj.P.Val <= 0.05
same_dir <- sign(res_d$log2FoldChange) == sign(res_e$logFC) & sign(res_d$log2FoldChange) == sign(res_v$logFC)

# Volcano plot (up to 4 top discoveries per direction, non-crossing ggrepel)
vdf <- data.frame(
  gene_id = rownames(res_d), symbol = symbols,
  lfc = res_d$log2FoldChange, pval = res_d$pvalue, padj = res_d$padj,
  stringsAsFactors = FALSE
)
vdf <- vdf[is.finite(vdf$lfc) & is.finite(vdf$pval), ]
vdf$neglog10p <- -log10(pmax(vdf$pval, 1e-300))
vdf$status <- ifelse(is.finite(vdf$padj) & vdf$padj <= 0.05 & vdf$lfc > 0, "Higher in HBV-HCC tumor",
              ifelse(is.finite(vdf$padj) & vdf$padj <= 0.05 & vdf$lfc < 0, "Lower in HBV-HCC tumor",
                     "Above FDR threshold or untested"))
vdf$status <- factor(vdf$status, levels = c("Above FDR threshold or untested", "Lower in HBV-HCC tumor", "Higher in HBV-HCC tumor"))
top_dn <- head(vdf[vdf$status == "Lower in HBV-HCC tumor" & nzchar(vdf$symbol), ][order(vdf$padj[vdf$status == "Lower in HBV-HCC tumor" & nzchar(vdf$symbol)], vdf$pval[vdf$status == "Lower in HBV-HCC tumor" & nzchar(vdf$symbol)]), ], 4L)
top_up <- head(vdf[vdf$status == "Higher in HBV-HCC tumor" & nzchar(vdf$symbol), ][order(vdf$padj[vdf$status == "Higher in HBV-HCC tumor" & nzchar(vdf$symbol)], vdf$pval[vdf$status == "Higher in HBV-HCC tumor" & nzchar(vdf$symbol)]), ], 4L)
assign_noncrossing <- function(pts, lx, ly_slots) {
  n <- nrow(pts)
  if (n <= 1L) { pts$lx <- lx; pts$ly <- ly_slots[seq_len(n)]; return(pts) }
  seg_cross <- function(ax, ay, bx, by, cx, cy, dx, dy) {
    ccw <- function(px, py, qx, qy, rx, ry) (ry - py) * (qx - px) - (qy - py) * (rx - px)
    (ccw(ax, ay, bx, by, cx, cy) * ccw(ax, ay, bx, by, dx, dy) < 0) &&
      (ccw(cx, cy, dx, dy, ax, ay) * ccw(cx, cy, dx, dy, bx, by) < 0)
  }
  perms <- function(v) {
    if (length(v) == 1L) return(list(v))
    out <- list()
    for (i in seq_along(v)) for (sub in perms(v[-i])) out[[length(out) + 1L]] <- c(v[i], sub)
    out
  }
  best_p <- seq_len(n); best_score <- Inf
  for (p in perms(seq_len(n))) {
    cross <- 0L
    for (i in 1:(n - 1L)) for (j in (i + 1L):n) {
      if (seg_cross(pts$lfc[i], pts$neglog10p[i], lx, ly_slots[p[i]],
                    pts$lfc[j], pts$neglog10p[j], lx, ly_slots[p[j]])) cross <- cross + 1L
    }
    score <- cross * 1e6 + sum(abs(ly_slots[p] - pts$neglog10p))
    if (score < best_score) { best_score <- score; best_p <- p }
  }
  pts$lx <- lx; pts$ly <- ly_slots[best_p]; pts
}
top_dn <- assign_noncrossing(top_dn, -10.8, c(90, 78, 69, 60))
top_up <- assign_noncrossing(top_up,   9.5, c(64, 54, 45, 36))
p_vol <- ggplot(vdf, aes(lfc, neglog10p, color = status)) +
  geom_vline(xintercept = 0, color = "#8b9792", linewidth = 0.4) +
  geom_point(data = vdf[vdf$status == "Above FDR threshold or untested", ], size = 0.9, alpha = 0.45) +
  geom_point(data = vdf[vdf$status != "Above FDR threshold or untested", ], size = 1.25, alpha = 0.78) +
  scale_color_manual(values = c("Above FDR threshold or untested" = "#b8c1c4",
                                "Lower in HBV-HCC tumor" = "#186692",
                                "Higher in HBV-HCC tumor" = "#a1451e")) +
  geom_segment(data = top_dn, aes(x = lfc, y = neglog10p, xend = lx + 0.25, yend = ly),
               color = "#186692", linewidth = 0.4, inherit.aes = FALSE) +
  geom_text(data = top_dn, aes(x = lx, y = ly, label = symbol), color = "#143547", size = 3.2,
            hjust = 1, inherit.aes = FALSE) +
  geom_segment(data = top_up, aes(x = lfc, y = neglog10p, xend = lx - 0.25, yend = ly),
               color = "#a1451e", linewidth = 0.4, inherit.aes = FALSE) +
  geom_text(data = top_up, aes(x = lx, y = ly, label = symbol), color = "#5e2510", size = 3.2,
            hjust = 0, inherit.aes = FALSE) +
  expand_limits(x = c(-13.8, 13.8)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", legend.title = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "#9aa5a0", linewidth = 0.4),
        plot.background = element_rect(fill = "white", color = NA)) +
  labs(x = "Tumor minus adjacent liver (log2 fold change)", y = "-log10 nominal p-value")
ggsave(file.path(figures_dir, "volcano.png"), p_vol, width = 7.4, height = 5.0, dpi = 180, bg = "white")

write_json(list(
  accession = "GSE138485", workflow_version = "2026-12-01", pairs = 32L, modeled = nrow(res_d), adjusted = sum(is.finite(res_d$padj)),
  deseq2_hits = sum(d_hit), deseq2_up = sum(d_hit & res_d$log2FoldChange > 0), deseq2_down = sum(d_hit & res_d$log2FoldChange < 0),
  edger_hits = sum(e_hit), limma_voom_hits = sum(v_hit),
  all_three_same_direction = sum(d_hit & e_hit & v_hit & same_dir, na.rm = TRUE),
  spearman_deseq2_edger = cor(res_d$log2FoldChange, res_e$logFC, method = "spearman", use = "pairwise.complete.obs"),
  excl_zfh028_deseq2_hits = sum(is.finite(res31$padj) & res31$padj <= 0.05),
  pca_variance = explained, count_total_range = range(qc$count_total), genes_detected_range = range(qc$genes_detected),
  qc_flags = qc_flags,
  versions = list(R = as.character(getRversion()), DESeq2 = as.character(packageVersion("DESeq2")),
                  edgeR = as.character(packageVersion("edgeR")), limma = as.character(packageVersion("limma")),
                  fgsea = as.character(packageVersion("fgsea")), msigdbr = as.character(packageVersion("msigdbr")))
), file.path(out_dir, "summary.json"), pretty = TRUE, auto_unbox = TRUE, digits = 8)
