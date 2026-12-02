# =========================================================================================
# Step 04 - Cell-type deconvolution (mMCP-counter and/or seqImmuCC) + gene attribution
#
#   Rscript R/04_deconvolution.R config/my_config.yaml
#
# MOUSE ONLY: both methods use mouse references.
#   mMCP-counter: marker-gene scores (arbitrary units), 16 immune + stromal populations.
#   seqImmuCC (LLSR): proportions (%) of 10 immune cell types from a 162-gene reference.
# For every sample set x method: estimates, Wilcoxon rank-sum per cell type (BH-corrected),
# power analysis, PERMANOVA, four figures (violin, heatmap, PCA, stacked bar), and - for each
# gene in deconvolution$attribution_genes - whether the gene is part of the method's own
# reference, plus its correlation with every cell-type estimate across samples.
# Needs: steps 01 and 02.   Outputs: <output_dir>/04_deconvolution/
# =========================================================================================

local({
  here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(here)) here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
  source(file.path(here, "00_utils.R"), local = globalenv())
})
cfg <- load_config(config_path_from_args())
D <- cfg$deconvolution
if (!isTRUE(D$enabled)) { log_msg("Step 04 skipped (deconvolution$enabled is false)"); quit(save = "no") }
methods <- intersect(as.character(unlist(D$methods)), c("mMCPcounter", "seqImmuCC"))
if (!length(methods)) stop("deconvolution$methods must include mMCPcounter and/or seqImmuCC", call. = FALSE)
gh <- c("cit-bioinfo/mMCP-counter" = "mMCPcounter", "omnideconv/immunedeconv" = "immunedeconv")
use_packages(cran = c("writexl", "dplyr", "tidyr", "tibble", "ggplot2", "ggrepel", "pheatmap", "RColorBrewer", "reshape2", "vegan"),
             bioc = "DESeq2", github = gh[gh %in% c(if ("mMCPcounter" %in% methods) "mMCPcounter", if ("seqImmuCC" %in% methods) "immunedeconv")])
if (!interactive()) pdf(NULL)
log_msg("Step 04: deconvolution (", paste(methods, collapse = ", "), ") - ", cfg$project_name)

REF <- cfg$groups$reference; CMP <- cfg$groups$comparison; GC <- cfg$group_colors
ATTR <- as.character(unlist(D$attribution_genes))
clean <- read_cleaned(cfg)
full  <- read_input_counts(cfg)

# ---- Marker / signature reference table --------------------------------------------------
rd <- out_dir(cfg, "decon", "00_marker_reference")
mean_expr <- data.frame(Gene = rownames(expr_by_symbol(full, cfg$sample_table$sample)),
                        Mean_norm_expr = rowMeans(expr_by_symbol(full, cfg$sample_table$sample)))
ref_sheets <- list(); summ <- list()
if ("mMCPcounter" %in% methods) {
  e <- new.env(); load(system.file("data", paste0("mMCPcounter_signatures_", D$mmcp_genome, ".RData"), package = "mMCPcounter"), envir = e)
  mm <- get(ls(e)[1], envir = e) |>
    transmute(Cell_Type = Denomination, Gene = Gene.Symbol, Ensembl_ID = ENSEMBL.ID) |>
    distinct(Cell_Type, Gene, .keep_all = TRUE) |>             # package lists some genes once per probe
    group_by(Cell_Type) |> mutate(N_markers = n()) |> ungroup() |>
    mutate(In_cleaned_data = Gene %in% clean$Gene_Name) |> left_join(mean_expr, by = "Gene") |> arrange(N_markers, Cell_Type)
  ref_sheets$mMCPcounter_markers <- mm
  summ$mm <- mm |> group_by(Method = "mMCP-counter", Cell_Type) |>
    summarise(N_genes = n(), N_found = sum(In_cleaned_data), Genes = paste(Gene, collapse = ", "), .groups = "drop") |>
    mutate(Note = ifelse(N_genes == 1, "single-gene score", ""))
}
if ("seqImmuCC" %in% methods) {
  sig <- read.table(system.file("extdata", "mouse_deconvolution", "sig_matr_seqImmuCC.txt", package = "immunedeconv"),
                    header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  in_data <- if (isTRUE(D$seqimmucc_use_unfiltered_genes)) full$Gene_Name else clean$Gene_Name
  sq <- lapply(rownames(sig), function(g) { v <- sort(unlist(sig[g, ]), decreasing = TRUE)
    data.frame(Gene = g, Dominant_Cell_Type = names(v)[1], Dominant_value = v[[1]], Second_Cell_Type = names(v)[2],
               Specificity_fold = ifelse(v[[2]] > 0, v[[1]] / v[[2]], Inf)) }) |> bind_rows() |>
    mutate(In_input_data = Gene %in% in_data) |> left_join(mean_expr, by = "Gene") |> arrange(Dominant_Cell_Type, desc(Specificity_fold))
  ref_sheets$seqImmuCC_by_dominant_type <- sq
  ref_sheets$seqImmuCC_full_matrix <- sig |> rownames_to_column("Gene")
  summ$sq <- sq |> group_by(Method = "seqImmuCC", Cell_Type = Dominant_Cell_Type) |>
    summarise(N_genes = n(), N_found = sum(In_input_data), Genes = paste(Gene, collapse = ", "), .groups = "drop") |>
    mutate(Note = "genes whose reference value peaks in this cell type; all genes inform every estimate")
  log_msg("  seqImmuCC signature genes found in input: ", sum(sq$In_input_data), " of ", nrow(sq))
}
writexl::write_xlsx(c(list(Summary_by_CellType = bind_rows(summ)), ref_sheets), file.path(rd, "marker_gene_reference.xlsx"))

# ---- Shared statistics + figures -------------------------------------------------------------
wilcoxon_table <- function(est, s) lapply(rownames(est), function(ct) {
  a <- as.numeric(est[ct, s$ref]); b <- as.numeric(est[ct, s$cmp])
  # exact = FALSE because estimates often contain ties (many cell types score 0 in several
  # samples), and the exact test can't handle ties
  w <- suppressWarnings(wilcox.test(b, a, exact = FALSE))
  data.frame(CellType = ct, Mean_ref = mean(a), Mean_cmp = mean(b), Median_ref = median(a), Median_cmp = median(b),
             Direction = ifelse(mean(b) > mean(a), paste("Higher in", CMP), paste("Lower in", CMP)),
             # With small groups, complete separation can be more informative than the p-value,
             # which can't drop below the floor reported in the power table
             Complete_separation = (min(b) > max(a)) | (max(b) < min(a)), W = unname(w$statistic), p_value = w$p.value)
}) |> bind_rows() |> mutate(p_adj_BH = p.adjust(p_value, "BH")) |> arrange(p_value) |>
  rename(!!paste0("Mean_", REF) := Mean_ref, !!paste0("Mean_", CMP) := Mean_cmp,
         !!paste0("Median_", REF) := Median_ref, !!paste0("Median_", CMP) := Median_cmp)

power_tables <- function(est, s) {
  # Smallest p-value an exact rank test can give with n per group, even with perfect separation
  floor_df <- data.frame(n_per_group = 3:8, min_exact_p = sapply(3:8, function(n) wilcox.test((n + 1):(2 * n), 1:n, exact = TRUE)$p.value))
  # Samples per group for 80% power (t-test, from the observed effect size), at alpha 0.05 and at a
  # Bonferroni alpha across cell types. A rough planning guide: estimates are rarely normal.
  ab <- 0.05 / nrow(est)
  eff <- lapply(rownames(est), function(ct) {
    a <- as.numeric(est[ct, s$ref]); b <- as.numeric(est[ct, s$cmp])
    sdp <- sqrt(((length(a) - 1) * var(a) + (length(b) - 1) * var(b)) / (length(a) + length(b) - 2)); dl <- abs(mean(b) - mean(a))
    nf <- function(al) tryCatch(ceiling(power.t.test(delta = dl, sd = sdp, sig.level = al, power = 0.8)$n), error = function(e) NA)
    if (!is.finite(dl / sdp) || dl == 0) data.frame(CellType = ct, Cohens_d = NA, n_alpha05 = NA, n_bonferroni = NA)
    else data.frame(CellType = ct, Cohens_d = dl / sdp, n_alpha05 = nf(0.05), n_bonferroni = nf(ab))
  }) |> bind_rows() |> arrange(desc(Cohens_d))
  list(Combinatorial_floor = floor_df, Effect_size_power = eff)
}

run_permanova <- function(est, s) {
  # Scaling puts every cell type on the same footing, so high-scoring types don't dominate the
  # distances. Cell types with zero variance can't be scaled and are dropped (and reported).
  keep <- apply(est, 1, var) > 1e-10
  z <- scale(t(est[keep, s$samples, drop = FALSE]))
  grp <- data.frame(Group = factor(ifelse(rownames(z) %in% s$ref, REF, CMP)))
  set.seed(cfg$seed)   # permutation p-values are random; a fixed seed makes them reproducible
  list(res = adonis2(dist(z) ~ Group, data = grp, permutations = D$permutations), dropped = rownames(est)[!keep])
}

sig_symbol <- function(p, q) ifelse(is.na(p), "n/a", ifelse(q < 0.001, "***", ifelse(q < 0.01, "**",
                       ifelse(q < 0.05, "*", ifelse(p < 0.05, "†", "ns")))))

make_figures <- function(est, st, s, method, unit_lab, d, is_prop) {
  grp <- setNames(c(rep(REF, length(s$ref)), rep(CMP, length(s$cmp))), s$samples); cts <- rownames(est)
  long <- reshape2::melt(est, varnames = c("CellType", "Sample"), value.name = "Value") |>
    mutate(Sample = as.character(Sample), Group = factor(grp[Sample], levels = c(REF, CMP)), CellType = factor(CellType, levels = cts))
  lab <- st |> transmute(CellType = factor(CellType, levels = cts), lab = sig_symbol(p_value, p_adj_BH))
  pa <- ggplot(long, aes(Group, Value, fill = Group)) + geom_violin(trim = FALSE, alpha = 0.45, scale = "width") +
    geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.85) + geom_jitter(width = 0.06, height = 0, size = 1.9) +
    geom_text(data = lab, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE, vjust = 1.4, size = 4.3, fontface = "bold") +
    facet_wrap(~ CellType, scales = "free_y", ncol = 4) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
    scale_fill_manual(values = GC) +
    labs(title = paste0(method, " estimates: ", REF, " vs. ", CMP, " - ", s$full_label),
         subtitle = "Wilcoxon rank-sum, BH-corrected: * q<0.05, ** q<0.01, *** q<0.001; † p<0.05 uncorrected only; ns", x = NULL, y = unit_lab) +
    theme_bw(base_size = 10) + theme(legend.position = "top", strip.text = element_text(size = 8))
  ggsave(file.path(d, paste0("Fig_a_violin_", method, "_", s$id, ".png")), pa, width = 12, height = 3 * ceiling(length(cts) / 4) + 1.5, dpi = 300)

  # Row z-scores: each cell type is compared across samples, not against other cell types
  z <- t(scale(t(est))); z[!is.finite(z)] <- 0
  within <- function(sm) if (length(sm) <= 2) sm else sm[hclust(dist(t(z[, sm, drop = FALSE])))$order]
  ord <- c(within(s$ref), within(s$cmp))
  pheatmap(z[, ord], color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100), breaks = seq(-2.5, 2.5, length.out = 101),
           cluster_rows = TRUE, cluster_cols = FALSE, gaps_col = length(s$ref),
           annotation_col = data.frame(Group = grp[ord], row.names = ord), annotation_colors = list(Group = GC),
           main = paste0(method, " (row z-score) - ", s$full_label), fontsize = 9,
           filename = file.path(d, paste0("Fig_b_heatmap_", method, "_", s$id, ".png")), width = 7, height = max(5, 0.35 * length(cts) + 2))

  keep <- apply(est, 1, var) > 1e-10
  pca <- prcomp(t(est[keep, , drop = FALSE]), center = TRUE, scale. = TRUE); ve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  pd <- data.frame(Sample = s$samples, Group = grp[s$samples], PC1 = pca$x[s$samples, 1], PC2 = pca$x[s$samples, 2])
  pc <- ggplot(pd, aes(PC1, PC2, color = Group, label = Sample)) + geom_point(size = 5) + geom_text_repel(show.legend = FALSE, size = 4.5) +
    scale_color_manual(values = GC) + labs(title = paste("PCA of samples by", method, "profile"), subtitle = s$full_label,
                                           x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)")) + theme_bw(base_size = 12)
  ggsave(file.path(d, paste0("Fig_c_PCA_", method, "_", s$id, ".png")), pc, width = 7, height = 6, dpi = 300)
  write.csv(as.data.frame(pca$rotation[, 1:2]) |> rownames_to_column("CellType"), file.path(d, paste0("Fig_c_PCA_loadings_", method, "_", s$id, ".csv")), row.names = FALSE)

  # mMCP-counter scores are not proportions. Rescaling them to 100% is for display only, and the
  # plot subtitle says so.
  comp <- if (is_prop) est else sweep(pmax(est, 0), 2, colSums(pmax(est, 0)), "/") * 100
  cl <- reshape2::melt(comp, varnames = c("CellType", "Sample"), value.name = "Pct") |>
    mutate(Sample = factor(as.character(Sample), levels = s$samples), Group = grp[as.character(Sample)])
  pdd <- ggplot(cl, aes(Sample, Pct, fill = CellType)) + geom_col(color = "white", linewidth = 0.2) +
    facet_grid(~ Group, scales = "free_x", space = "free_x") + scale_fill_manual(values = colorRampPalette(brewer.pal(12, "Paired"))(length(cts))) +
    labs(title = paste0(method, " composition per sample - ", s$full_label),
         subtitle = if (is_prop) "Model-estimated proportions (sum to 100% by construction)" else "DISPLAY ONLY: scores rescaled to 100% per sample; not proportions",
         x = NULL, y = "% of total", fill = "Cell type") + theme_bw(base_size = 11) + theme(plot.subtitle = element_text(size = 9, face = "italic"))
  ggsave(file.path(d, paste0("Fig_d_stacked_bar_", method, "_", s$id, ".png")), pdd, width = 9, height = 6, dpi = 300)
  ve
}

attribution <- function(est, expr, s, method, d) {
  for (g in ATTR) {
    if (!g %in% rownames(expr)) { log_msg("    attribution gene ", g, " not found in data - skipped"); next }
    a <- setNames(as.numeric(expr[g, s$samples]), s$samples)
    in_ref <- if (method == "mMCPcounter") {
      hit <- ref_sheets$mMCPcounter_markers |> filter(Gene == g)
      data.frame(Gene = g, Is_reference_gene = nrow(hit) > 0, Cell_types = paste(hit$Cell_Type, collapse = ", "))
    } else if (g %in% rownames(sig)) data.frame(Gene = g, Cell_Type = colnames(sig), Reference_value = as.numeric(sig[g, ]))
    else data.frame(Gene = g, Is_reference_gene = FALSE)
    cors <- lapply(rownames(est), function(ct) {
      y <- as.numeric(est[ct, s$samples])
      # Correlation is undefined when a cell type's estimate is the same in every sample
      if (var(y) < 1e-10) return(data.frame(CellType = ct, Pearson_r = NA, Pearson_p = NA, Spearman_rho = NA, Spearman_p = NA))
      pe <- suppressWarnings(cor.test(a, y)); sp <- suppressWarnings(cor.test(a, y, method = "spearman"))
      data.frame(CellType = ct, Pearson_r = unname(pe$estimate), Pearson_p = pe$p.value, Spearman_rho = unname(sp$estimate), Spearman_p = sp$p.value)
    }) |> bind_rows() |> arrange(desc(abs(Pearson_r)))
    ad <- out_dir(cfg, "decon", s$id, method, paste0("attribution_", g))
    writexl::write_xlsx(list(Correlations = cors, Expression_per_sample = data.frame(Sample = s$samples, Group = c(rep(REF, length(s$ref)), rep(CMP, length(s$cmp))), Normalized = a),
                             In_method_reference = in_ref), file.path(ad, paste0(g, "_correlations_", s$id, ".xlsx")))
    lv <- c(cors$CellType[!is.na(cors$Pearson_r)], cors$CellType[is.na(cors$Pearson_r)])
    pd <- lapply(rownames(est), function(ct) data.frame(Sample = s$samples, Group = factor(c(rep(REF, length(s$ref)), rep(CMP, length(s$cmp))), levels = c(REF, CMP)),
                                                       Expr = a, CellType = ct, Value = as.numeric(est[ct, s$samples]))) |> bind_rows() |> mutate(CellType = factor(CellType, levels = lv))
    rl <- cors |> mutate(lab = ifelse(is.na(Pearson_r), "r = NA", sprintf("r = %.2f, p %s", Pearson_r, ifelse(Pearson_p < 0.001, "< 0.001", sprintf("= %.3f", Pearson_p)))),
                         CellType = factor(CellType, levels = lv))
    ps <- ggplot(pd, aes(Expr, Value)) + geom_smooth(method = "lm", se = FALSE, color = "grey55", linewidth = 0.4, formula = y ~ x) +
      geom_point(aes(color = Group), size = 2.6) + geom_text_repel(aes(label = Sample, color = Group), size = 2.4, show.legend = FALSE) +
      geom_text(data = rl, aes(x = -Inf, y = Inf, label = lab), hjust = -0.05, vjust = 1.4, size = 3, inherit.aes = FALSE) +
      facet_wrap(~ CellType, scales = "free_y", ncol = 4) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) + scale_color_manual(values = GC) +
      labs(title = paste0(g, " expression vs. each ", method, " estimate - ", s$full_label), subtitle = "Panels ordered by |Pearson r|. Each point = one sample.",
           x = paste(g, "normalized count"), y = paste(method, "estimate")) + theme_bw(base_size = 10) + theme(legend.position = "top")
    ggsave(file.path(ad, paste0(g, "_scatter_", s$id, ".png")), ps, width = 12, height = 3 * ceiling(nrow(est) / 4) + 1.5, dpi = 300)
    top <- cors |> filter(!is.na(Pearson_r)) |> slice(1)
    log_msg(sprintf("    %s: top correlate %s (r = %.2f)", g, top$CellType, top$Pearson_r))
  }
}

# ---- Run ---------------------------------------------------------------------------------------
summary_rows <- list()
for (s in cfg$sets) {
  log_msg("  ", s$full_label)
  e_clean <- expr_by_symbol(clean, s$samples)
  for (m in methods) {
    d <- out_dir(cfg, "decon", s$id, m)
    if (m == "mMCPcounter") {
      est <- as.matrix(as.data.frame(mMCPcounter.estimate(e_clean, features = "Gene.Symbol", genomeVersion = D$mmcp_genome))[, s$samples])
      diag <- NULL; unit <- "mMCP-counter score (a.u.)"; prop <- FALSE
    } else {
      # Some seqImmuCC signature genes have Rik/Gm names that step 01's filters remove, so it can
      # run on the unfiltered genes instead
      e_in <- if (isTRUE(D$seqimmucc_use_unfiltered_genes)) expr_by_symbol(full, s$samples) else e_clean
      fit <- as.data.frame(deconvolute_seqimmucc(e_in, algorithm = "LLSR"))[, s$samples]
      # LLSR returns fit diagnostics as extra rows; keep them apart from the cell-type estimates
      diag <- fit[rownames(fit) %in% c("Correlation", "RSEM"), , drop = FALSE] |> rownames_to_column("Metric")
      est <- as.matrix(fit[!rownames(fit) %in% c("Correlation", "RSEM"), , drop = FALSE]); unit <- "seqImmuCC proportion (%)"; prop <- TRUE
    }
    writexl::write_xlsx(c(list(Estimates = as.data.frame(est) |> rownames_to_column("CellType")), if (!is.null(diag)) list(Fit_Diagnostics = diag)),
                        file.path(d, paste0("01_estimates_", m, "_", s$id, ".xlsx")))
    write.csv(as.data.frame(est) |> rownames_to_column("CellType"), file.path(d, paste0("01_estimates_", m, "_", s$id, ".csv")), row.names = FALSE)
    st <- wilcoxon_table(est, s); write_both(st, file.path(d, paste0("02_wilcoxon_", m, "_", s$id)))
    writexl::write_xlsx(power_tables(est, s), file.path(d, paste0("03_power_", m, "_", s$id, ".xlsx")))
    pm <- run_permanova(est, s)
    # Number of distinct ways to split the samples into the two groups. PERMANOVA can't give a
    # p-value below 1 / n_split, however many permutations are run.
    n_split <- choose(length(s$samples), length(s$ref)); if (length(s$ref) == length(s$cmp)) n_split <- n_split / 2
    capture.output({ cat("PERMANOVA:", m, "-", s$full_label, "\n"); if (length(pm$dropped)) cat("Zero-variance cell types dropped:", paste(pm$dropped, collapse = ", "), "\n")
                     print(pm$res); cat("\n", n_split, "distinct group splits -> smallest possible p ~", signif(1 / n_split, 2), "\n") },
                   file = file.path(d, paste0("04_permanova_", m, "_", s$id, ".txt")))
    ve <- make_figures(est, st, s, m, unit, d, prop)
    attribution(est, e_clean, s, m, d)
    summary_rows[[paste(s$id, m)]] <- data.frame(Sample_set = s$id, Method = m, N_celltypes = nrow(est),
      Nominal_p05 = sum(st$p_value < 0.05, na.rm = TRUE), BH_q05 = sum(st$p_adj_BH < 0.05, na.rm = TRUE),
      Complete_separation = paste(st$CellType[st$Complete_separation %in% TRUE], collapse = "; "),
      PERMANOVA_R2 = pm$res$R2[1], PERMANOVA_p = pm$res$`Pr(>F)`[1], PC1_pct = ve[1])
  }
}
summ_all <- bind_rows(summary_rows); print(summ_all, row.names = FALSE, digits = 3)
writexl::write_xlsx(summ_all, file.path(out_dir(cfg, "decon"), "deconvolution_summary.xlsx"))
log_msg("Step 04 done -> ", out_dir(cfg, "decon"))
