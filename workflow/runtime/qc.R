# Count-level quality control (depth, rRNA fraction, sex-marker concordance,
# per-pair anomaly checks) and neutral 4-panel monochrome visual QC verification
# sheet for paired bulk RNA-seq cohorts.

NUCLEAR_RRNA_ENTREZ_IDS <- c(
  "100008587", "100008588", "100008589",
  "100861532", "106631777", "106631781", "106632259", "106632260",
  "106632261", "106632264", "109864271", "109864272", "109864273",
  "109864279", "109864280", "109864281", "109864282", "109910379",
  "109910380", "109910382"
)
MT_RRNA_ENTREZ_IDS <- c("4549", "4550")  # MT-RNR1 (12S), MT-RNR2 (16S) — polyadenylated in mitochondria

XIST_ENTREZ <- c("7503", "213742")  # Human XIST, Mouse Xist
Y_CHR_ENTREZ <- c(
  "6192", "8653", "8284", "7404", "9086", "7544", "8287",  # Human Y markers
  "26900", "20592", "22290", "26908", "22767", "22768"     # Mouse Y markers
)
Y_CHR_SYMBOLS <- c(
  "RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY", "USP9Y",
  "Ddx3y", "Kdm5d", "Uty", "Eif2s3y", "Zfy1", "Zfy2"
)

resolve_gene_annotations <- function(gene_ids, symbols = NULL) {
  ids <- as.character(gene_ids)
  sym <- rep(NA_character_, length(ids))
  if (!is.null(symbols)) {
    mapped <- unname(symbols[ids])
    ok <- !is.na(mapped) & nzchar(mapped) & mapped != "-"
    sym[ok] <- as.character(mapped[ok])
  }
  gtype <- rep(NA_character_, length(ids))
  is_numeric <- length(ids) > 0L && mean(grepl("^[0-9]+$", head(ids, 200L))) > 0.7
  if (is_numeric && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    need <- is.na(sym)
    if (any(need)) {
      org_sym <- suppressMessages(AnnotationDbi::mapIds(
        org.Hs.eg.db::org.Hs.eg.db, keys = ids[need], column = "SYMBOL",
        keytype = "ENTREZID", multiVals = "first"
      ))
      sym[need] <- unname(org_sym)
    }
    org_type <- suppressMessages(AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db, keys = ids, column = "GENETYPE",
      keytype = "ENTREZID", multiVals = "first"
    ))
    gtype <- unname(org_type)
  } else if (!is_numeric) {
    missing <- is.na(sym)
    sym[missing] <- ids[missing]
  }
  list(ids = ids, symbol = sym, genetype = gtype)
}

compute_sample_qc_metrics <- function(counts, selected, symbols = NULL) {
  ann <- resolve_gene_annotations(rownames(counts), symbols)
  ids <- ann$ids
  sym <- ann$symbol
  gtype <- ann$genetype

  totals <- as.numeric(colSums(counts))
  detected <- as.integer(colSums(counts > 0))
  denom <- pmax(totals, 1)

  # Nuclear cytoplasmic rRNA read percentage (excludes poly-A mitochondrial rRNAs MT-RNR1/MT-RNR2)
  mt_rrna_mask <- (ids %in% MT_RRNA_ENTREZ_IDS) |
    (!is.na(sym) & grepl("^(MT-RNR|MTRNR)", sym, ignore.case = TRUE))
  rrna_mask <- !mt_rrna_mask & (
    (ids %in% NUCLEAR_RRNA_ENTREZ_IDS) |
    (!is.na(gtype) & gtype == "rRNA") |
    (!is.na(sym) & grepl("^(RNA45S|RNA28S|RNA18S|RNA5-8S|RNA5S|RN45S)", sym, ignore.case = TRUE))
  )
  rrna_counts <- if (any(rrna_mask)) as.numeric(colSums(counts[rrna_mask, , drop = FALSE])) else rep(0, ncol(counts))
  mt_rrna_counts <- if (any(mt_rrna_mask)) as.numeric(colSums(counts[mt_rrna_mask, , drop = FALSE])) else rep(0, ncol(counts))
  rrna_pct <- round(100 * rrna_counts / denom, 2)
  mt_rrna_pct <- round(100 * mt_rrna_counts / denom, 2)
  non_rrna_millions <- round((totals - rrna_counts) / 1e6, 3)

  # Sex-marker CPM (XIST vs core Y-chromosome panel)
  xist_mask <- (ids %in% XIST_ENTREZ) |
    (!is.na(sym) & toupper(sym) == "XIST") |
    grepl("^ENSG00000229807(\\.|$)", ids)
  y_mask <- (ids %in% Y_CHR_ENTREZ) |
    (!is.na(sym) & toupper(sym) %in% toupper(Y_CHR_SYMBOLS))

  xist_raw <- if (any(xist_mask)) as.numeric(colSums(counts[xist_mask, , drop = FALSE])) else rep(NA_real_, ncol(counts))
  y_raw <- if (any(y_mask)) as.numeric(colSums(counts[y_mask, , drop = FALSE])) else rep(NA_real_, ncol(counts))
  xist_cpm <- if (all(is.na(xist_raw))) rep(NA_real_, ncol(counts)) else round(xist_raw / denom * 1e6, 2)
  y_chr_cpm <- if (all(is.na(y_raw))) rep(NA_real_, ncol(counts)) else round(y_raw / denom * 1e6, 2)

  inferred_sex <- rep("indeterminate", ncol(counts))
  if (!all(is.na(xist_cpm)) && !all(is.na(y_chr_cpm))) {
    is_male <- is.finite(y_chr_cpm) & is.finite(xist_cpm) &
      y_chr_cpm >= 10 & (xist_cpm < 20 | y_chr_cpm >= 10 * xist_cpm)
    is_female <- is.finite(y_chr_cpm) & is.finite(xist_cpm) &
      xist_cpm >= 20 & (y_chr_cpm < 10 | xist_cpm >= 10 * y_chr_cpm)
    inferred_sex[is_male] <- "male"
    inferred_sex[is_female] <- "female"
  }

  data.frame(
    sample = selected$sample,
    group = selected$label,
    unit = selected$unit,
    role = selected$group,
    count_total = totals,
    genes_detected = detected,
    rrna_pct = rrna_pct,
    mt_rrna_pct = mt_rrna_pct,
    non_rrna_millions = non_rrna_millions,
    xist_cpm = xist_cpm,
    y_chr_cpm = y_chr_cpm,
    inferred_sex = inferred_sex,
    stringsAsFactors = FALSE
  )
}

compute_pair_qc_metrics <- function(expression, pca_df, sample_qc, selected) {
  units <- unique(selected$unit)
  n_pairs <- length(units)

  # Per-pair expression deltas (numerator - denominator)
  deltas <- matrix(NA_real_, nrow = nrow(expression), ncol = n_pairs, dimnames = list(rownames(expression), units))
  for (i in seq_along(units)) {
    u <- units[[i]]
    s_den <- selected$sample[selected$unit == u & selected$group == "denominator"][[1L]]
    s_num <- selected$sample[selected$unit == u & selected$group == "numerator"][[1L]]
    deltas[, i] <- expression[, s_num] - expression[, s_den]
  }
  mean_delta <- rowMeans(deltas, na.rm = TRUE)
  variances <- apply(expression, 1, var)
  top500 <- head(order(variances, decreasing = TRUE), min(500L, nrow(expression)))

  rows <- lapply(seq_along(units), function(i) {
    u <- units[[i]]
    s_den <- selected$sample[selected$unit == u & selected$group == "denominator"][[1L]]
    s_num <- selected$sample[selected$unit == u & selected$group == "numerator"][[1L]]
    q_den <- sample_qc[sample_qc$sample == s_den, ][1L, ]
    q_num <- sample_qc[sample_qc$sample == s_num, ][1L, ]

    pc1_shift <- NA_real_
    pc2_shift <- NA_real_
    pc_dist <- NA_real_
    if (!is.null(pca_df)) {
      p_den <- pca_df[pca_df$sample == s_den, ][1L, ]
      p_num <- pca_df[pca_df$sample == s_num, ][1L, ]
      pc1_shift <- round(p_num$PC1 - p_den$PC1, 3)
      pc2_shift <- round(p_num$PC2 - p_den$PC2, 3)
      pc_dist <- round(sqrt(pc1_shift^2 + pc2_shift^2), 3)
    }

    # Leave-self-out cohort mean delta when >= 3 pairs so self doesn't inflate correlation
    other_mean <- if (n_pairs >= 3L) rowMeans(deltas[, -i, drop = FALSE], na.rm = TRUE) else mean_delta
    c_all <- suppressWarnings(cor(deltas[, i], other_mean, use = "complete.obs"))
    c_500 <- suppressWarnings(cor(deltas[top500, i], other_mean[top500], use = "complete.obs"))

    d1 <- q_den$count_total
    d2 <- q_num$count_total
    depth_ratio <- round(max(d1, d2) / max(1, min(d1, d2)), 2)
    min_m <- round(min(d1, d2) / 1e6, 2)
    max_rrna <- round(max(q_den$rrna_pct, q_num$rrna_pct, na.rm = TRUE), 2)

    sex_den <- q_den$inferred_sex
    sex_num <- q_num$inferred_sex
    sex_conc <- if (sex_den %in% c("male", "female") && sex_num %in% c("male", "female")) {
      sex_den == sex_num
    } else if (sex_den != sex_num && (sex_den %in% c("male", "female") || sex_num %in% c("male", "female"))) {
      FALSE
    } else {
      NA
    }

    data.frame(
      unit = u,
      denominator = s_den,
      numerator = s_num,
      pc1_shift = pc1_shift,
      pc2_shift = pc2_shift,
      pc_distance = pc_dist,
      pair_corr_all = round(c_all, 4),
      pair_corr_top500 = round(c_500, 4),
      depth_ratio = depth_ratio,
      min_count_millions = min_m,
      max_rrna_pct = max_rrna,
      sex_denominator = sex_den,
      sex_numerator = sex_num,
      sex_concordant = sex_conc,
      stringsAsFactors = FALSE
    )
  })
  pq <- do.call(rbind, rows)

  med_corr <- median(pq$pair_corr_top500, na.rm = TRUE)
  pq$qc_flag <- vapply(seq_len(nrow(pq)), function(i) {
    flags <- character()
    if (n_pairs >= 5L && is.finite(med_corr) && med_corr > 0.30 &&
        is.finite(pq$pair_corr_top500[[i]]) && pq$pair_corr_top500[[i]] < -0.25) {
      flags <- c(flags, "reversed_pair")
    }
    if (isFALSE(pq$sex_concordant[[i]])) {
      flags <- c(flags, "sex_discordant")
    }
    if (is.finite(pq$max_rrna_pct[[i]]) && pq$max_rrna_pct[[i]] >= 40) {
      flags <- c(flags, "high_rrna")
    }
    if ((is.finite(pq$min_count_millions[[i]]) && pq$min_count_millions[[i]] < 3.0) ||
        (is.finite(pq$depth_ratio[[i]]) && pq$depth_ratio[[i]] >= 5.0)) {
      flags <- c(flags, "shallow_library")
    }
    if (!length(flags)) "ok" else paste(flags, collapse = ",")
  }, character(1))
  pq
}

summarize_qc_flags <- function(sample_qc, pair_qc) {
  list(
    high_rrna_libraries = sum(sample_qc$rrna_pct >= 40, na.rm = TRUE),
    max_rrna_pct = max(sample_qc$rrna_pct, na.rm = TRUE),
    shallow_libraries = sum(sample_qc$count_total < 3e6, na.rm = TRUE),
    sex_discordant_pairs = sum(pair_qc$sex_concordant %in% FALSE, na.rm = TRUE),
    reversed_pairs = sum(grepl("reversed_pair", pair_qc$qc_flag, fixed = TRUE)),
    flagged_units = unname(as.list(pair_qc$unit[pair_qc$qc_flag != "ok"]))
  )
}

plot_neutral_qc_sheet <- function(sample_qc, pca_df, pair_qc, variance, out_path,
                                  study_title = "Neutral 4-panel QC verification sheet",
                                  role_labels = c(denominator = "Baseline / Reference",
                                                  numerator = "Follow-up / Target")) {
  if (!requireNamespace("patchwork", quietly = TRUE)) return(invisible(NULL))

  den_lbl <- unname(role_labels[["denominator"]])
  num_lbl <- unname(role_labels[["numerator"]])
  shape_map <- stats::setNames(c(21L, 17L), c(den_lbl, num_lbl))

  mono_theme <- ggplot2::theme_minimal(base_size = 10.5) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "#e6e7e6", linewidth = 0.35),
      plot.title = ggplot2::element_text(face = "bold", size = 11, color = "#1f2321"),
      plot.subtitle = ggplot2::element_text(size = 8.8, color = "#5b615e"),
      axis.title = ggplot2::element_text(size = 9.2, color = "#2f3532"),
      axis.text = ggplot2::element_text(size = 8.4, color = "#4c524f"),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 8.6),
      plot.background = ggplot2::element_rect(fill = "white", color = NA)
    )

  # Panel A: Library depth & rRNA%
  sq <- sample_qc
  sq$role_lbl <- factor(ifelse(sq$role == "denominator", den_lbl, num_lbl), levels = c(den_lbl, num_lbl))
  sq$label_pt <- ifelse(
    sq$rrna_pct >= 40,
    paste0(sq$unit, " (", round(sq$rrna_pct, 0), "% rRNA)"),
    ifelse(sq$count_total < 3e6, paste0(sq$unit, " (", sprintf("%.1fM", sq$count_total / 1e6), ")"), "")
  )
  pA <- ggplot2::ggplot(sq, ggplot2::aes(count_total / 1e6, genes_detected / 1e3, shape = role_lbl)) +
    ggplot2::geom_point(ggplot2::aes(size = pmax(2.0, pmin(5.2, 2.2 + rrna_pct / 25))),
                        color = "#2f3532", fill = "white", stroke = 0.9, show.legend = FALSE) +
    ggplot2::scale_shape_manual(values = shape_map) +
    ggplot2::scale_size_identity() +
    ggplot2::labs(
      title = "A. Library depth and gene detection",
      subtitle = sprintf("Depth %.1fM-%.1fM; max rRNA %.1f%% (larger point = higher rRNA%%)",
                         min(sq$count_total) / 1e6, max(sq$count_total) / 1e6, max(sq$rrna_pct, na.rm = TRUE)),
      x = "Total read counts (millions)", y = "Genes detected (thousands)"
    ) +
    mono_theme
  if (any(nzchar(sq$label_pt)) && requireNamespace("ggrepel", quietly = TRUE)) {
    pA <- pA +
      ggplot2::expand_limits(x = max(sq$count_total / 1e6) * 1.08,
                             y = c(min(sq$genes_detected / 1e3) * 0.96, max(sq$genes_detected / 1e3) * 1.02)) +
      ggrepel::geom_text_repel(
        data = sq[nzchar(sq$label_pt), , drop = FALSE],
        ggplot2::aes(label = label_pt), size = 2.5, color = "#2f3532",
        max.overlaps = 15, box.padding = 0.45, point.padding = 0.35, force = 4,
        segment.color = "#8c928f", segment.size = 0.3, seed = 42, show.legend = FALSE
      )
  }

  # Panel B: Paired PCA with ALL pair connectors drawn cleanly
  pd <- pca_df
  pd$role_lbl <- factor(ifelse(pd$role == "denominator", den_lbl, num_lbl), levels = c(den_lbl, num_lbl))
  seg_df <- merge(
    pd[pd$role == "denominator", c("unit", "PC1", "PC2")],
    pd[pd$role == "numerator", c("unit", "PC1", "PC2")],
    by = "unit", suffixes = c("_den", "_num")
  )
  pB <- ggplot2::ggplot(pd, ggplot2::aes(PC1, PC2)) +
    ggplot2::geom_segment(data = seg_df,
                          ggplot2::aes(x = PC1_den, y = PC2_den, xend = PC1_num, yend = PC2_num),
                          color = "#9aa19d", linewidth = 0.48, inherit.aes = FALSE) +
    ggplot2::geom_point(ggplot2::aes(shape = role_lbl), size = 2.4, color = "#2f3532", fill = "white", stroke = 0.85) +
    ggplot2::scale_shape_manual(values = shape_map) +
    ggplot2::labs(
      title = "B. Paired sample PCA",
      subtitle = sprintf("%d matched pairs (all pair links drawn)", nrow(pair_qc)),
      x = sprintf("PC1 (%.1f%%)", variance[1]), y = sprintf("PC2 (%.1f%%)", variance[2])
    ) +
    mono_theme
  if (nrow(seg_df) <= 15L && requireNamespace("ggrepel", quietly = TRUE)) {
    lbl_df <- data.frame(unit = seg_df$unit,
                         PC1 = (seg_df$PC1_den + seg_df$PC1_num) / 2,
                         PC2 = (seg_df$PC2_den + seg_df$PC2_num) / 2)
    pB <- pB + ggrepel::geom_text_repel(
      data = lbl_df, ggplot2::aes(label = unit), size = 2.6, color = "#4c524f",
      max.overlaps = 15, box.padding = 0.25, segment.size = 0.25, segment.color = "#b4bab6"
    )
  } else if (any(pair_qc$qc_flag != "ok") && requireNamespace("ggrepel", quietly = TRUE)) {
    flg <- seg_df[seg_df$unit %in% pair_qc$unit[pair_qc$qc_flag != "ok"], , drop = FALSE]
    lbl_df <- data.frame(unit = flg$unit,
                         PC1 = (flg$PC1_den + flg$PC1_num) / 2,
                         PC2 = (flg$PC2_den + flg$PC2_num) / 2)
    pB <- pB + ggrepel::geom_text_repel(
      data = lbl_df, ggplot2::aes(label = unit), size = 2.6, color = "#2f3532",
      max.overlaps = 15, box.padding = 0.40, point.padding = 0.35, force = 3,
      segment.size = 0.25, segment.color = "#8c928f", seed = 42
    )
  }

  # Panel C: Within-pair PC1 shift bars (sorted)
  pq_ord <- pair_qc[order(pair_qc$pc1_shift), ]
  pq_ord$unit_f <- factor(pq_ord$unit, levels = pq_ord$unit)
  pC <- ggplot2::ggplot(pq_ord, ggplot2::aes(pc1_shift, unit_f)) +
    ggplot2::geom_vline(xintercept = 0, color = "#2f3532", linewidth = 0.5, linetype = "dashed") +
    ggplot2::geom_col(fill = "#5f6864", width = 0.72) +
    ggplot2::labs(
      title = sprintf("C. Within-pair PC1 shift (%s - %s)", num_lbl, den_lbl),
      subtitle = sprintf("Median top-500 pair correlation: %.2f", median(pair_qc$pair_corr_top500, na.rm = TRUE)),
      x = "PC1 shift", y = "Patient / unit"
    ) +
    mono_theme +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = if (nrow(pq_ord) > 20L) 6.4 else 8.2))

  # Panel D: Sex-marker concordance (XIST vs Y-chromosome panel)
  if (!all(is.na(sq$xist_cpm)) && !all(is.na(sq$y_chr_cpm))) {
    sq$lx <- log10(sq$xist_cpm + 1)
    sq$ly <- log10(sq$y_chr_cpm + 1)
    s_seg <- merge(
      sq[sq$role == "denominator", c("unit", "lx", "ly")],
      sq[sq$role == "numerator", c("unit", "lx", "ly")],
      by = "unit", suffixes = c("_den", "_num")
    )
    pD <- ggplot2::ggplot(sq, ggplot2::aes(lx, ly)) +
      ggplot2::geom_segment(data = s_seg,
                            ggplot2::aes(x = lx_den, y = ly_den, xend = lx_num, yend = ly_num),
                            color = "#9aa19d", linewidth = 0.45, inherit.aes = FALSE) +
      ggplot2::geom_point(ggplot2::aes(shape = role_lbl), size = 2.4, color = "#2f3532", fill = "white", stroke = 0.85, show.legend = FALSE) +
      ggplot2::scale_shape_manual(values = shape_map) +
      ggplot2::expand_limits(x = c(0, 2.2), y = c(0, 2.2)) +
      ggplot2::labs(
        title = "D. Sex-marker concordance (XIST vs. Y-chr)",
        subtitle = sprintf("Sex-discordant pairs: %d / %d",
                           sum(pair_qc$sex_concordant %in% FALSE, na.rm = TRUE), nrow(pair_qc)),
        x = "log10(XIST CPM + 1)", y = "log10(Y-chr panel CPM + 1)"
      ) +
      mono_theme
    disc_units <- pair_qc$unit[pair_qc$sex_concordant %in% FALSE]
    if (length(disc_units) && requireNamespace("ggrepel", quietly = TRUE)) {
      d_seg <- s_seg[s_seg$unit %in% disc_units, , drop = FALSE]
      d_lbl <- data.frame(unit = d_seg$unit,
                          lx = (d_seg$lx_den + d_seg$lx_num) / 2,
                          ly = (d_seg$ly_den + d_seg$ly_num) / 2)
      pD <- pD + ggrepel::geom_text_repel(
        data = d_lbl, ggplot2::aes(label = unit), size = 2.6, color = "#2f3532",
        box.padding = 0.30, segment.size = 0.28, segment.color = "#8c928f"
      )
    }
  } else {
    # Fallback Panel D when sex markers are absent from matrix: pair correlation bars
    pq_c <- pair_qc[order(pair_qc$pair_corr_top500), ]
    pq_c$unit_f <- factor(pq_c$unit, levels = pq_c$unit)
    pD <- ggplot2::ggplot(pq_c, ggplot2::aes(pair_corr_top500, unit_f)) +
      ggplot2::geom_vline(xintercept = 0, color = "#2f3532", linewidth = 0.5, linetype = "dashed") +
      ggplot2::geom_col(fill = "#5f6864", width = 0.72) +
      ggplot2::labs(
        title = "D. Within-pair correlation (top-500 variable genes)",
        subtitle = "XIST/Y-chr markers unavailable in matrix",
        x = "Correlation vs. leave-one-out cohort mean delta", y = "Patient / unit"
      ) +
      mono_theme
  }

  combined <- (pA + pB) / (pC + pD) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      title = study_title,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 12.5, color = "#1f2321", hjust = 0),
        legend.position = "bottom",
        plot.background = ggplot2::element_rect(fill = "white", color = NA)
      )
    )
  ggplot2::ggsave(out_path, combined, width = 10.6, height = 7.8, dpi = 180, bg = "white")
}
