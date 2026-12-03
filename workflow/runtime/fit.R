args <- commandArgs(trailingOnly = TRUE)
script_flag <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
runtime_dir <- if (length(script_flag)) dirname(normalizePath(sub("^--file=", "", script_flag[[1L]]))) else getwd()
setwd(args[[1L]])
library_path <- Sys.getenv("GEO_R_LIBRARY")
if (!dir.exists(library_path)) stop("Restore the project-local R library with setup.R.")
.libPaths(c(library_path, .Library), include.site = FALSE)
if (file.exists(file.path(runtime_dir, "qc.R"))) source(file.path(runtime_dir, "qc.R"))

lock <- jsonlite::read_json(Sys.getenv("GEO_R_LOCK"))
req_minor <- sub("^([0-9]+\\.[0-9]+)\\..*$", "\\1", lock$R$Version)
cur_minor <- paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = ".")
if (cur_minor != req_minor) {
  stop("Expected R ", req_minor, ".x (renv.lock pins ", lock$R$Version, "), got ", as.character(getRversion()), ".")
}
for (name in names(lock$Packages)) {
  if (packageDescription(name, fields = "Version") != lock$Packages[[name]]$Version) {
    stop("Version differs from renv.lock for ", name, ". Run setup.R to restore the environment.")
  }
}

cohort <- jsonlite::read_json("cohort.json", simplifyVector = TRUE)
write_tsv <- function(table, path) write.table(table, path, sep = "\t", quote = TRUE, row.names = FALSE)
write_summary <- function(summary) {
  jsonlite::write_json(summary, "summary.json", pretty = TRUE, auto_unbox = TRUE, digits = 10)
}

plot_condition_labels <- function() {
  roles <- c("denominator", "numerator")
  labels <- cohort$comparison$display_labels
  if (is.null(labels)) labels <- cohort$comparison[roles]
  vapply(unlist(labels[roles]), function(label) paste(strwrap(label, width = 27), collapse = "\n"),
         character(1))
}

visit_scales <- function() {
  labels <- plot_condition_labels()
  list(
    ggplot2::scale_color_manual(values = c(denominator = "#155e4a", numerator = "#97472b"),
                               breaks = names(labels), labels = labels),
    ggplot2::scale_shape_manual(values = c(denominator = 16L, numerator = 17L),
                               breaks = names(labels), labels = labels)
  )
}

plot_library_qc <- function(sample_qc, roles) {
  sample_qc$role <- roles
  plot <- ggplot2::ggplot(sample_qc, ggplot2::aes(count_total / 1e6, genes_detected / 1e3)) +
    ggplot2::geom_point(ggplot2::aes(color = role, shape = role), size = 3) +
    visit_scales() +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank()) +
    ggplot2::labs(x = "Total counts (millions)", y = "Genes detected (thousands)", color = NULL, shape = NULL)
  ggplot2::ggsave("library-qc.png", plot, width = 7.4, height = 3.6, dpi = 180, bg = "white")
}

# PCA is computed before the fit from genes selected by overall variance.
sample_pca <- function(expression, selected, sample_qc, transform) {
  variances <- apply(expression, 1, var)
  features <- head(order(variances, decreasing = TRUE), 500L)
  if (sum(variances[features] > 0) < 2L) return(NULL)
  pca <- prcomp(t(expression[features, , drop = FALSE]), rank. = 2L)
  explained <- 100 * pca$sdev[1:2]^2 / sum(pca$sdev^2)
  d <- data.frame(sample = row.names(pca$x), group = selected$label,
                  unit = selected$unit, role = selected$group, pca$x[, 1:2])
  write_tsv(d, "pca.tsv")

  before <- d[d$role == "denominator", ]
  after <- d[d$role == "numerator", ]
  after <- after[match(before$unit, after$unit), ]
  axes_overlap <- vapply(c("PC1", "PC2"), function(axis) {
    max(min(before[[axis]]), min(after[[axis]])) <= min(max(before[[axis]]), max(after[[axis]]))
  }, logical(1))
  pairs <- data.frame(unit = before$unit, denominator = before$sample, numerator = after$sample,
                      PC1 = before$PC1, PC2 = before$PC2, after_PC1 = after$PC1, after_PC2 = after$PC2)
  pairs$distance <- sqrt((pairs$after_PC1 - pairs$PC1)^2 + (pairs$after_PC2 - pairs$PC2)^2)
  write_tsv(pairs, "pca-pairs.tsv")
  distances <- as.matrix(dist(d[c("PC1", "PC2")]))
  matched <- outer(d$unit, d$unit, "==")
  different <- distances[upper.tri(distances) & !matched]
  diag(distances) <- Inf
  nearest_mates <- sum(apply(distances, 1, which.min) == max.col(matched & row(matched) != col(matched)))
  largest <- pairs[which.max(pairs$distance), ]
  largest_qc <- sample_qc[match(c(largest$denominator, largest$numerator), sample_qc$sample), ]

  show_pair_links <- nrow(pairs) <= 40L
  plot <- ggplot2::ggplot(d, ggplot2::aes(PC1, PC2))
  if (show_pair_links) {
    plot <- plot + ggplot2::geom_segment(data = pairs, ggplot2::aes(xend = after_PC1, yend = after_PC2),
                                         color = "#aab4ad", linewidth = if (nrow(pairs) <= 12L) .55 else .40,
                                         alpha = if (nrow(pairs) <= 12L) 1.0 else 0.72)
  }
  plot <- plot +
    ggplot2::geom_point(ggplot2::aes(color = role, shape = role), size = if (show_pair_links) 3.2 else 2.3) +
    visit_scales() +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank()) +
    ggplot2::labs(x = sprintf("PC1 · %.1f%%", explained[1]), y = sprintf("PC2 · %.1f%%", explained[2]),
                  color = NULL, shape = NULL)
  ggplot2::ggsave("pca.png", plot, width = 7.4, height = 4.5, dpi = 180, bg = "white")
  list(features = length(features), variance = explained, axes_overlap = all(axes_overlap), transform = transform,
       show_pair_links = show_pair_links,
       nearest_mates = nearest_mates, median_matched = median(pairs$distance),
       median_other = median(different), largest = as.list(largest[1, ]),
       largest_counts = largest_qc$count_total, largest_detected = largest_qc$genes_detected)
}

variance_stabilized_counts <- function(dds, normalized) {
  transformed <- if (sum(rowMeans(normalized) > 1) >= 1000L) {
    DESeq2::vst(dds, blind = TRUE)
  } else {
    DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
  }
  expression <- SummarizedExperiment::assay(transformed)
  if (!all(is.finite(expression))) stop("The transformed counts contained nonfinite values.")
  expression
}

wald_results <- function(dds) {
  dds <- DESeq2::DESeq(dds, quiet = TRUE, parallel = FALSE)
  as.data.frame(DESeq2::results(dds, contrast = c("group", "numerator", "denominator"), alpha = 0.05))
}

edge_results <- function(y, meta) {
  design <- model.matrix(~ unit + group, meta)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE, legacy = FALSE)
  test <- edgeR::glmQLFTest(fit, coef = "groupnumerator")
  result <- edgeR::topTags(test, n = Inf, sort.by = "none")$table
  data.frame(log2FoldChange = result$logFC, logCPM = result$logCPM,
             stat = result$F, pvalue = result$PValue, padj = result$FDR, row.names = rownames(result))
}

fit_results <- function(counts, meta, method) {
  if (method == "edgeR") return(edge_results(edgeR::normLibSizes(edgeR::DGEList(counts)), meta))
  wald_results(DESeq2::DESeqDataSetFromMatrix(counts, meta, ~ unit + group))
}

voom_results <- function(counts, meta) {
  y <- edgeR::normLibSizes(edgeR::DGEList(counts))
  design <- model.matrix(~ unit + group, meta)
  fit <- edgeR::voomLmFit(y, design, keep.EList = FALSE)
  fit <- limma::eBayes(fit, robust = TRUE)
  result <- limma::topTable(fit, coef = "groupnumerator", number = Inf, sort.by = "none")
  data.frame(log2FoldChange = result$logFC, pvalue = result$P.Value, padj = result$adj.P.Val,
             row.names = rownames(result))
}

fdr_pass <- function(fdr) is.finite(fdr) & fdr <= .05

three_method_panel <- function(primary, alternate, voom, method, alternate_method) {
  fits <- setNames(list(primary, alternate, voom), c(method, alternate_method, "limma-voom"))
  fits <- fits[c("DESeq2", "edgeR", "limma-voom")]
  shared <- Reduce("&", lapply(fits, function(x) is.finite(x$pvalue)))
  genes <- data.frame(gene_id = primary$gene_id)
  summaries <- list()
  for (name in names(fits)) {
    fit <- fits[[name]]
    common_fdr <- rep(NA_real_, nrow(fit))
    common_fdr[shared] <- p.adjust(fit$pvalue[shared], method = "BH")
    prefix <- gsub("-", "_", tolower(name), fixed = TRUE)
    genes[[paste0(prefix, "_log2_fold_change")]] <- fit$log2FoldChange
    genes[[paste0(prefix, "_pvalue")]] <- fit$pvalue
    genes[[paste0(prefix, "_fdr")]] <- fit$padj
    genes[[paste0(prefix, "_fdr_shared_tests")]] <- common_fdr
    package <- if (name == "limma-voom") "limma" else name
    summaries[[name]] <- list(method = name, version = packageDescription(package, fields = "Version"),
                              modeled = nrow(fit), adjusted = sum(is.finite(fit$padj)),
                              hits = sum(fdr_pass(fit$padj)),
                              common_hits = sum(fdr_pass(common_fdr)))
  }
  write_tsv(genes, "method-results.tsv")
  unanimous <- Reduce("&", lapply(fits, function(x) fdr_pass(x$padj)))
  ref_sign <- sign(primary$log2FoldChange)
  same_sign <- Reduce("&", lapply(fits, function(x) sign(x$log2FoldChange) == ref_sign))
  list(status = "complete", methods = unname(summaries), shared_tests = sum(shared),
       all_same_direction = sum(unanimous & same_sign, na.rm = TRUE))
}

compare_methods <- function(counts, meta, primary, method, choice) {
  alternate_method <- if (method == "DESeq2") "edgeR" else "DESeq2"
  if (choice$fractional_counts) {
    return(list(status = "unavailable", alternative = alternate_method,
                reason = "The three-method panel runs on integer counts in this workflow. The selected author matrix contains fractional estimates."))
  }
  alternate <- tryCatch(fit_results(counts, meta, alternate_method), error = identity)
  if (inherits(alternate, "error")) {
    return(list(status = "failed", alternative = alternate_method, reason = conditionMessage(alternate)))
  }
  stopifnot(identical(primary$gene_id, row.names(alternate)))
  shared <- is.finite(primary$pvalue) & is.finite(alternate$pvalue)
  common_bh <- function(pvalues) {
    adjusted <- rep(NA_real_, length(pvalues))
    adjusted[shared] <- p.adjust(pvalues[shared], method = "BH")
    adjusted
  }
  primary_common <- common_bh(primary$pvalue)
  alternate_common <- common_bh(alternate$pvalue)
  primary_hit <- fdr_pass(primary$padj)
  alternate_hit <- fdr_pass(alternate$padj)
  both <- primary_hit & alternate_hit
  same_sign <- sign(primary$log2FoldChange) == sign(alternate$log2FoldChange)
  classification <- rep("neither method", nrow(primary))
  classification[primary_hit & !alternate_hit] <- paste(method, "only")
  classification[alternate_hit & !primary_hit] <- paste(alternate_method, "only")
  classification[both] <- "both methods, different direction"
  classification[both & !is.na(same_sign) & same_sign] <- "both methods, same direction"

  write_tsv(data.frame(gene_id = primary$gene_id,
                       primary_method = method, alternative_method = alternate_method,
                       primary_log2_fold_change = primary$log2FoldChange,
                       alternative_log2_fold_change = alternate$log2FoldChange,
                       primary_pvalue = primary$pvalue, alternative_pvalue = alternate$pvalue,
                       primary_fdr = primary$padj, alternative_fdr = alternate$padj,
                       primary_fdr_shared_tests = primary_common, alternative_fdr_shared_tests = alternate_common,
                       call_at_5_percent = classification), "method-comparison.tsv")
  voom <- tryCatch(voom_results(counts, meta), error = identity)
  if (!inherits(voom, "error") && !identical(primary$gene_id, rownames(voom))) {
    voom <- simpleError("limma-voom returned a different modeled gene roster")
  }
  panel <- if (inherits(voom, "error")) {
    list(status = "failed", reason = conditionMessage(voom))
  } else {
    three_method_panel(primary, alternate, voom, method, alternate_method)
  }
  list(status = "complete", alternative = alternate_method, panel = panel,
       alternative_version = packageDescription(alternate_method, fields = "Version"),
       primary_hits = sum(primary_hit), alternative_hits = sum(alternate_hit),
       primary_adjusted = sum(is.finite(primary$padj)), alternative_adjusted = sum(is.finite(alternate$padj)),
       both = sum(both), both_same_direction = sum(both & same_sign, na.rm = TRUE),
       shared_tests = sum(shared), primary_common_hits = sum(fdr_pass(primary_common)),
       alternative_common_hits = sum(fdr_pass(alternate_common)),
       rank_correlation = suppressWarnings(cor(primary$log2FoldChange, alternate$log2FoldChange,
                                               method = "spearman", use = "pairwise.complete.obs")))
}

pair_addition <- function(counts, meta, selected, qc, symbols, log_counts, result, comparison, method) {
  reference <- comparison$reference_samples
  baseline <- fit_results(counts[, reference, drop = FALSE], droplevels(meta[reference, ]), method)
  stopifnot(identical(rownames(baseline), result$gene_id))
  ids <- result$gene_id
  changes <- data.frame(gene_id = ids, symbol = unname(symbols[ids]),
                        reference_log2_fold_change = baseline$log2FoldChange,
                        expanded_log2_fold_change = result$log2FoldChange,
                        reference_pvalue = baseline$pvalue, expanded_pvalue = result$pvalue,
                        reference_fdr = baseline$padj, expanded_fdr = result$padj)
  write_tsv(changes, "pair-addition.tsv")

  added <- selected$sample %in% comparison$added_samples
  samples <- data.frame(selected[c("sample", "unit", "label")],
                        count_total = qc$count_total, genes_detected = qc$genes_detected, added = added)
  write_tsv(samples, "pair-addition-samples.tsv")
  tracked <- comparison$tracked_genes
  if (!length(tracked)) tracked <- head(ids[order(baseline$pvalue, decreasing = FALSE)], 7L)
  tracked_rows <- match(intersect(tracked, ids), ids)
  weakened <- opposed <- 0L
  if (length(tracked_rows)) {
    track <- ids[tracked_rows]
    start <- baseline$log2FoldChange[tracked_rows]
    end <- result$log2FoldChange[tracked_rows]
    weakened <- sum(abs(end) < abs(start))
    plot_rows <- lapply(levels(meta$unit), function(unit) {
      pair <- meta$unit == unit
      before <- log_counts[track, pair & meta$group == "denominator"]
      after <- log_counts[track, pair & meta$group == "numerator"]
      data.frame(gene_id = track, unit = unit, change = unname(after - before), added = any(added[pair]))
    })
    plot_data <- do.call(rbind, plot_rows)
    write_tsv(plot_data, "pair-addition-expression.tsv")
    plot_data$cohort <- factor(plot_data$added, levels = c(FALSE, TRUE), labels = c("Original pairs", "Added pairs"))
    plot_data <- plot_data[order(plot_data$added), ]
    labels <- symbols[rev(track)]
    missing <- is.na(labels) | !nzchar(labels)
    labels[missing] <- names(labels)[missing]
    repeated <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
    labels[repeated] <- names(labels)[repeated]
    plot_data$gene <- factor(plot_data$gene_id, levels = rev(track), labels = unname(labels))
    change_label <- if (method == "edgeR") "Within-pair change in log₂ CPM" else
      "Within-pair change in log₂ size-factor-normalized counts plus one"
    plot <- ggplot2::ggplot(plot_data, ggplot2::aes(change, gene, color = cohort, shape = cohort)) +
      ggplot2::geom_vline(xintercept = 0, color = "#66756e", linewidth = .45) +
      ggplot2::geom_point(size = 2.7, position = ggplot2::position_jitter(width = 0, height = .12, seed = 9)) +
      ggplot2::scale_color_manual(values = c("#808e87", "#126249")) +
      ggplot2::scale_shape_manual(values = c(16, 18)) +
      ggplot2::labs(x = change_label,
                    y = NULL, color = NULL, shape = NULL) +
      ggplot2::theme_minimal(base_size = 13) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "top")
    ggplot2::ggsave("pair-addition.png", plot, width = 6.3, height = max(3, 1.5 + .32 * length(track)), dpi = 180, bg = "white")
    if (sum(added) == 2L) opposed <- sum(sign(plot_data$change[plot_data$added]) * sign(start) < 0)
  }
  list(reference_pairs = length(reference) / 2L, expanded_pairs = nrow(meta) / 2L,
       genes = nrow(result), reference_hits = sum(fdr_pass(baseline$padj)), expanded_hits = sum(fdr_pass(result$padj)),
       median_absolute_log2_fold_change_difference = median(abs(result$log2FoldChange - baseline$log2FoldChange)),
       rank_correlation = cor(result$log2FoldChange, baseline$log2FoldChange, method = "spearman"),
       tracked = length(tracked_rows), requested_genes = length(tracked), weakened = weakened, opposed = opposed)
}

heatmap_labels <- function(ids, symbols) {
  label <- unname(symbols[ids])
  source <- rep("Author matrix", length(ids))
  missing <- is.na(label) | !nzchar(label) | label == "-"
  if (any(missing) && !is.null(cohort$sources$gene_annotation)) {
    info <- read.delim(gzfile(args[[3L]]), colClasses = "character", check.names = FALSE, quote = "")
    lookup <- ids[missing]
    mapped <- info$Symbol[match(lookup, info$GeneID)]
    ensembl <- is.na(mapped) & grepl("^ENS[A-Z]*G[0-9]+(\\.[0-9]+)?$", lookup)
    if (any(ensembl)) {
      keys <- sub("\\.[0-9]+$", "", lookup[ensembl])
      rows <- grepl("Ensembl:", info$dbXrefs, fixed = TRUE)
      crossrefs <- lapply(strsplit(info$dbXrefs[rows], "|", fixed = TRUE),
                          function(fields) grep("^Ensembl:", fields, value = TRUE))
      xref <- sub("^Ensembl:", "", unlist(crossrefs))
      genes <- rep(info$Symbol[rows], lengths(crossrefs))
      single <- !duplicated(xref) & !duplicated(xref, fromLast = TRUE)
      mapped[ensembl] <- genes[single][match(keys, xref[single])]
    }
    label[missing] <- mapped
    source[missing] <- "NCBI Gene"
  }
  missing <- is.na(label) | !nzchar(label) | label == "-"
  source[missing] <- "Matrix identifier"
  display <- ifelse(missing, ids, label)
  repeated <- duplicated(display) | duplicated(display, fromLast = TRUE)
  display[repeated & !missing] <- paste0(display[repeated & !missing], " (", ids[repeated & !missing], ")")
  data.frame(gene_id = ids, gene_symbol = ifelse(missing, "", label), label = display, source = source)
}

plot_pair_effects <- function(effects, labels) {
  ids <- head(labels$gene_id, 10L)
  points <- effects[effects$gene_id %in% ids & is.finite(effects$change), ]
  if (!nrow(points)) return(0L)
  points$gene <- factor(points$gene_id, levels = rev(ids))
  means <- do.call(rbind, lapply(split(points, points$gene, drop = TRUE), function(rows) {
    n <- nrow(rows)
    average <- mean(rows$change)
    margin <- if (n >= 2L) qt(.975, df = n - 1L) * sd(rows$change) / sqrt(n) else NA_real_
    data.frame(gene = rows$gene[1L], average = average, lower = average - margin, upper = average + margin)
  }))
  intervals <- means[is.finite(means$lower) & is.finite(means$upper), ]
  plot <- ggplot2::ggplot(points, ggplot2::aes(change, gene)) +
    ggplot2::geom_vline(xintercept = 0, color = "#808e87", linewidth = .45, linetype = "dashed") +
    ggplot2::geom_point(color = "#155e4a", alpha = .28, size = 1.5,
                        position = ggplot2::position_jitter(width = 0, height = .14, seed = 9L)) +
    ggplot2::geom_errorbar(data = intervals, ggplot2::aes(xmin = lower, xmax = upper, y = gene),
                          orientation = "y", inherit.aes = FALSE, width = .20, color = "#161d19",
                          linewidth = .6) +
    ggplot2::geom_point(data = means, ggplot2::aes(average, gene), color = "#161d19", shape = 18, size = 3) +
    ggplot2::scale_y_discrete(labels = setNames(labels$label, labels$gene_id)) +
    ggplot2::labs(x = expression("Within-pair change in normalized " * log[2] * " expression"), y = NULL) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), panel.grid.major.y = ggplot2::element_blank())
  ggplot2::ggsave("pair-effects.png", plot, width = 6.3, height = max(2.2, 1.35 + .30 * nrow(means)),
                  dpi = 180, bg = "white")
  nrow(means)
}

pair_effects <- function(log_counts, meta, labels) {
  ids <- labels$gene_id
  effects <- lapply(levels(meta$unit), function(unit) {
    before <- rownames(meta)[meta$unit == unit & meta$group == "denominator"]
    after <- rownames(meta)[meta$unit == unit & meta$group == "numerator"]
    data.frame(gene_id = ids, unit = unit, denominator = before, numerator = after,
               change = unname(log_counts[ids, after] - log_counts[ids, before]))
  })
  rows <- do.call(rbind, effects)
  write_tsv(rows, "pair-effects.tsv")
  changes <- do.call(cbind, lapply(effects, function(pair) pair$change))
  list(genes = length(ids), opposing_directions = sum(rowSums(changes > 0) > 0 & rowSums(changes < 0) > 0),
       plotted = plot_pair_effects(rows, labels))
}

plan_refits <- function(counts, meta, hits, method) {
  units <- levels(meta$unit)
  if (length(units) - 1L < cohort$comparison$minimum_pairs) {
    return(list(status = "skipped", reason = "Omitting a pair would take the fit below the workflow’s pair minimum."))
  }
  if (!nrow(hits)) {
    return(list(status = "skipped", reason = "The full fit had no genes at the 5% FDR threshold to track."))
  }
  dir.create(".sensitivity")
  saveRDS(list(counts = counts, meta = meta, units = units,
               hits = hits[c("gene_id", "log2FoldChange")], method = method,
               minimum = cohort$comparison$min_total_count),
          ".sensitivity/inputs.rds", compress = FALSE)
  write.table(data.frame(omitted_unit = units, status = "pending",
                         elapsed_seconds = NA_real_, error = ""), "refit-status.tsv",
              sep = "\t", quote = TRUE, qmethod = "double", row.names = FALSE)
  list(status = "pending", refits = 0L, requested = length(units), primary_hits = nrow(hits))
}

fit_omission <- function(input, unit) {
  keep <- input$meta$unit != unit
  reduced <- input$counts[, keep, drop = FALSE]
  reduced <- reduced[rowSums(reduced) >= input$minimum, , drop = FALSE]
  fit_results(reduced, droplevels(input$meta[keep, , drop = FALSE]), input$method)
}

collect_refits <- function(input, state, checkpoints) {
  stopifnot(identical(state$omitted_unit, input$units))
  hits <- input$hits
  refits <- lapply(seq_along(input$units), function(i) {
    unit <- input$units[[i]]
    if (state$status[[i]] != "complete") {
      return(data.frame(omitted_unit = unit, gene_id = hits$gene_id,
                        full_log2_fold_change = hits$log2FoldChange,
                        refit_log2_fold_change = NA_real_, refit_padj = NA_real_,
                        refit_total_hits = NA_integer_, error = state$error[[i]]))
    }
    refit <- readRDS(file.path(checkpoints, sprintf("%d.rds", i)))
    refit_hits <- refit[match(hits$gene_id, row.names(refit)), ]
    data.frame(omitted_unit = unit, gene_id = hits$gene_id,
               full_log2_fold_change = hits$log2FoldChange,
               refit_log2_fold_change = refit_hits$log2FoldChange, refit_padj = refit_hits$padj,
               refit_total_hits = sum(refit$padj <= .05, na.rm = TRUE), error = "")
  })
  write_tsv(do.call(rbind, refits), "pair-sensitivity.tsv")

  successful <- Filter(function(refit) all(!nzchar(refit$error)), refits)
  if (!length(successful)) {
    return(list(status = "incomplete", refits = 0L, requested = length(input$units)))
  }
  effects <- do.call(cbind, lapply(successful, function(refit) refit$refit_log2_fold_change))
  adjusted <- do.call(cbind, lapply(successful, function(refit) refit$refit_padj))
  pass <- is.finite(adjusted) & adjusted <= .05
  same_direction <- sign(effects) == sign(hits$log2FoldChange)
  list(status = if (length(successful) == length(input$units)) "complete" else "incomplete",
       refits = length(successful), requested = length(input$units), primary_hits = nrow(hits),
       stable_direction = sum(rowSums(same_direction, na.rm = TRUE) == ncol(effects)),
       stable_fdr = sum(rowSums(pass) == ncol(adjusted)),
       primary_hits_per_refit = range(colSums(pass)))
}

if (length(args) > 3L) {
  checkpoints <- args[[2L]]
  input <- readRDS(file.path(checkpoints, "inputs.rds"))
  if (args[[4L]] == "refit") {
    set.seed(0L)
    unit <- input$units[[as.integer(args[[5L]])]]
    saveRDS(fit_omission(input, unit), args[[6L]], compress = FALSE)
  } else if (args[[4L]] == "collect") {
    status <- read.delim("refit-status.tsv", colClasses = "character", na.strings = NULL)
    summary <- jsonlite::read_json("summary.json")
    summary$sensitivity <- collect_refits(input, status, checkpoints)
    write_summary(summary)
  }
  quit(save = "no", status = 0L)
}

count_source <- if (length(cohort$count_fixture)) "Synthetic test matrix" else
  if (length(cohort$count_input)) "Authors’ count matrix" else "NCBI bulk count matrix"
count_finding <- if (length(cohort$count_fixture)) cohort$count_fixture$description else
  if (is.null(cohort$counts_sha256)) "Unavailable for this workflow" else "Verified at staging"
qc <- data.frame(check = c(count_source, "Study comparison", "Fit"),
                 finding = c(count_finding,
                             if (is.null(cohort$comparison)) cohort$reason else
                               paste(cohort$comparison$numerator, "minus", cohort$comparison$denominator),
                             cohort$decision))
if (length(cohort$publication_review)) {
  publication <- cohort$publication_review
  qc <- rbind(qc, data.frame(check = publication$check,
                             finding = paste0(publication$status, ". ", publication$finding)))
}
if (length(cohort$samples)) {
  write_tsv(cohort$samples[setdiff(names(cohort$samples), "annotations")], "samples.tsv")
}
if (cohort$decision == "hold") {
  qc$finding[qc$check == "Fit"] <- paste("Withheld.", cohort$reason)
  write_tsv(qc, "checks.tsv")
  write_summary(list(status = "hold", reason = cohort$reason))
} else {
  method <- cohort$method_choice$primary
  input <- read.delim(gzfile(args[[2L]]), row.names = "GeneID", check.names = FALSE,
                      quote = if (!is.null(cohort$count_input)) "" else "\"")
  symbols <- if ("GeneSymbol" %in% names(input)) setNames(input$GeneSymbol, rownames(input)) else
    setNames(rep(NA_character_, nrow(input)), rownames(input))
  selected <- cohort$samples[match(cohort$included, cohort$samples$sample), ]
  counts <- as.matrix(input[, selected$sample, drop = FALSE])
  stopifnot(all(is.finite(counts)), all(counts >= 0), (method == "edgeR" || all(counts == floor(counts))),
            !anyDuplicated(colnames(counts)))
  meta <- data.frame(row.names = selected$sample, unit = factor(selected$unit),
                     group = factor(selected$group, levels = c("denominator", "numerator")))
  stopifnot(all(table(meta$unit, meta$group) == 1))
  sample_qc <- if (exists("compute_sample_qc_metrics")) {
    compute_sample_qc_metrics(counts, selected, symbols)
  } else {
    data.frame(sample = selected$sample, group = selected$label,
               count_total = colSums(counts), genes_detected = colSums(counts > 0))
  }
  write_tsv(sample_qc, "sample-qc.tsv")
  plot_library_qc(sample_qc, selected$group)
  filter_samples <- if (length(cohort$pair_addition)) cohort$pair_addition$reference_samples else selected$sample
  keep <- rowSums(counts[, filter_samples, drop = FALSE]) >= cohort$comparison$min_total_count
  design <- model.matrix(~ unit + group, meta)
  design_rank <- qr(design)$rank
  stopifnot(design_rank == ncol(design), nrow(design) > design_rank)
  count_checks <- list(input_genes = nrow(counts), retained_genes = sum(keep),
                       count_total_range = range(sample_qc$count_total),
                       detected_range = range(sample_qc$genes_detected),
                       zero_libraries = sum(sample_qc$count_total == 0))
  filtered <- counts[keep, , drop = FALSE]
  empty <- sample_qc$count_total == 0
  problem <- "zero total counts"
  if (!any(empty) && any(keep)) {
    empty <- colSums(filtered) == 0
    problem <- "zero counts after gene filtering"
  }
  reason <- NULL
  if (any(empty)) {
    labels <- sprintf("%s (%s)", selected$sample, selected$label)
    mates <- match(paste(selected$unit, rev(levels(meta$group))[as.integer(meta$group)]),
                   paste(selected$unit, selected$group))
    details <- sprintf("%s has %s. Its paired library is %s.", labels[empty], problem, labels[mates[empty]])
    reason <- paste(details, collapse = " ")
  } else if (!any(keep)) {
    reason <- "No genes met the total-count threshold."
  }
  if (length(reason)) {
    qc$finding[qc$check == "Fit"] <- paste("Withheld after count QC.", reason)
    withheld <- cohort$samples[setdiff(names(cohort$samples), "annotations")]
    withheld$disposition[withheld$disposition == "included"] <- "eligible; fit withheld"
    write_tsv(withheld, "samples.tsv")
    write_tsv(qc, "checks.tsv")
    write_summary(list(status = "hold", reason = reason, qc = count_checks, pairs = cohort$comparison$pairs))
    capture.output(sessionInfo(), file = "environment.txt")
    quit(save = "no", status = 0L)
  }

  set.seed(0L)
  if (method == "edgeR") {
    y <- edgeR::normLibSizes(edgeR::DGEList(filtered))
    log_counts <- edgeR::cpm(y, log = TRUE, prior.count = 2)
    pca <- sample_pca(log_counts, selected, sample_qc, "TMM-normalized log₂ counts per million")
  } else {
    dds <- DESeq2::DESeqDataSetFromMatrix(filtered, meta, design = ~ unit + group)
    dds <- DESeq2::estimateSizeFactors(dds)
    normalized <- DESeq2::counts(dds, normalized = TRUE)
    log_counts <- log2(normalized + 1)
    vst_counts <- tryCatch(variance_stabilized_counts(dds, normalized), error = identity)
    if (inherits(vst_counts, "error")) {
      pca <- sample_pca(log_counts, selected, sample_qc, "log₂ of size-factor-normalized counts plus one")
      if (!is.null(pca)) pca$fallback <- conditionMessage(vst_counts)
    } else {
      pca <- sample_pca(vst_counts, selected, sample_qc, "DESeq2 variance-stabilized counts")
    }
  }
  pca_expr <- if (method == "edgeR") log_counts else if (!inherits(vst_counts, "error")) vst_counts else log_counts
  pair_qc <- NULL
  qc_flags <- NULL
  if (exists("compute_pair_qc_metrics") && file.exists("pca.tsv")) {
    pca_df <- read.delim("pca.tsv", stringsAsFactors = FALSE)
    pair_qc <- compute_pair_qc_metrics(pca_expr, pca_df, sample_qc, selected)
    write_tsv(pair_qc, "pair-qc.tsv")
    qc_flags <- summarize_qc_flags(sample_qc, pair_qc)
    if (!is.null(pca) && exists("plot_neutral_qc_sheet")) {
      rl <- plot_condition_labels()
      try(plot_neutral_qc_sheet(sample_qc, pca_df, pair_qc, pca$variance, "qc-sheet.png",
                                study_title = sprintf("%s · Neutral 4-panel QC verification sheet",
                                                      if (!is.null(cohort$accession)) cohort$accession else "Paired RNA-seq"),
                                role_labels = c(denominator = gsub("\n", " ", rl[["denominator"]], fixed = TRUE),
                                                numerator = gsub("\n", " ", rl[["numerator"]], fixed = TRUE))),
          silent = TRUE)
    }
  }
  results <- if (method == "edgeR") edge_results(y, meta) else wald_results(dds)
  results <- data.frame(gene_id = row.names(results), results, check.names = FALSE)
  write_tsv(results, "results.tsv")
  eligible <- results[is.finite(results$pvalue), ]
  eligible <- eligible[order(eligible$padj, eligible$pvalue, -abs(eligible$log2FoldChange),
                             eligible$gene_id, na.last = TRUE), ]
  candidates <- head(eligible, 20)
  write_tsv(candidates, "candidates.tsv")
  passing <- is.finite(results$padj) & results$padj <= .05
  observed <- sum(passing)
  effect_directions <- list(higher = sum(results$log2FoldChange[passing] > 0, na.rm = TRUE),
                            lower = sum(results$log2FoldChange[passing] < 0, na.rm = TRUE))
  heatmap_ready <- nrow(candidates) > 0
  effects <- NULL
  if (heatmap_ready) {
    display <- selected$sample[order(meta$group, meta$unit)]
    scaled <- t(scale(t(log_counts[candidates$gene_id, display, drop = FALSE])))
    scaled[!is.finite(scaled)] <- 0
    write_tsv(data.frame(gene_id = row.names(scaled), scaled, check.names = FALSE), "heatmap.tsv")
    labels <- heatmap_labels(row.names(scaled), symbols)
    write_tsv(labels, "heatmap-labels.tsv")
    effects <- pair_effects(log_counts, meta, labels)
    tiles <- data.frame(gene = factor(rep(row.names(scaled), ncol(scaled)), levels = rev(row.names(scaled))),
                        sample = factor(rep(colnames(scaled), each = nrow(scaled)), levels = display),
                        z = as.vector(scaled))
    tiles$group <- factor(selected$group[match(tiles$sample, selected$sample)],
                          levels = c("denominator", "numerator"))
    plot <- ggplot2::ggplot(tiles, ggplot2::aes(sample, gene, fill = z)) +
      ggplot2::geom_tile(color = "white", linewidth = .16) +
      ggplot2::scale_y_discrete(labels = setNames(labels$label, labels$gene_id)) +
      ggplot2::facet_grid(. ~ group, scales = "free_x", space = "free_x",
                          labeller = ggplot2::as_labeller(plot_condition_labels())) +
      ggplot2::scale_fill_gradient2(low = "#155e4a", mid = "#faf9f3", high = "#a04d30", name = "Row z score") +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "bottom",
                     axis.text.x = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "bold")) +
      ggplot2::labs(x = "Samples grouped by study condition", y = "Gene")
    ggplot2::ggsave("heatmap.png", plot, width = 8.4, height = 6.3, dpi = 180)
  }
  write_tsv(rbind(qc, data.frame(check = c("Complete pairs", "Modeled genes", "Genes at 5% FDR"),
                               finding = c(cohort$comparison$pairs, nrow(results), observed))), "checks.tsv")
  sensitivity <- plan_refits(counts, meta, results[passing, ], method)
  addition <- if (length(cohort$pair_addition)) {
    pair_addition(filtered, meta, selected, sample_qc, symbols, log_counts, results, cohort$pair_addition, method)
  }
  method_comparison <- compare_methods(filtered, meta, results, method, cohort$method_choice)
  write_summary(list(status = "fit", pairs = cohort$comparison$pairs, modeled = nrow(results),
                     p_values = nrow(eligible), adjusted_p_values = sum(is.finite(results$padj)),
                     fdr_hits = observed, effect_directions = effect_directions,
                     heatmap = heatmap_ready, heatmap_genes = nrow(candidates),
                     heatmap_hits = sum(candidates$padj <= .05, na.rm = TRUE),
                     method = method, method_version = packageDescription(method, fields = "Version"),
                     pair_addition = addition, method_comparison = method_comparison,
                     qc = count_checks, qc_flags = qc_flags, pca = pca, sensitivity = sensitivity, pair_effects = effects,
                     design_rank = design_rank,
                     residual_df = nrow(design) - design_rank))
}
capture.output(sessionInfo(), file = "environment.txt")
