# =========================================================================================
# Step 02 - Differential expression (DESeq2 + fold-change shrinkage) and volcano plots
#
#   Rscript R/02_deseq2_volcano.R config/my_config.yaml
#
# For every sample set: DESeq2 on raw counts (design ~ group, reference = groups$reference),
# low-count filter, Wald test, BH-adjusted p-values, shrunken log2 fold changes, DEG calls
# (padj < padj_cutoff AND |log2FC| > log2(fold_change_cutoff)), a volcano plot with
# y = -log10(adjusted p), and a count-outlier (Cook's distance) table. Then the DEG overlap
# between all sample sets.
# Needs: step 01.   Outputs: <output_dir>/02_deg/
# =========================================================================================

local({
  here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(here)) here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
  source(file.path(here, "00_utils.R"), local = globalenv())
})
cfg <- load_config(config_path_from_args())
use_packages(cran = c("readxl", "writexl", "dplyr", "ggplot2", "ggrepel"), bioc = c("DESeq2", "apeglm"))
if (!interactive()) pdf(NULL)
log_msg("Step 02: DESeq2 - ", cfg$project_name)

P <- cfg$deseq2
FC_CUT <- log2(P$fold_change_cutoff)
REF <- cfg$groups$reference; CMP <- cfg$groups$comparison
if (P$shrinkage == "ashr") use_packages(cran = "ashr")
clean <- read_cleaned(cfg)

run_deseq <- function(s) {
  cts <- round(as.matrix(clean[, paste0(s$samples, "_raw")])); rownames(cts) <- clean$Gene_ID; colnames(cts) <- s$samples
  cd <- data.frame(row.names = s$samples, condition = factor(c(rep(REF, length(s$ref)), rep(CMP, length(s$cmp))), levels = c(REF, CMP)))
  dds <- DESeqDataSetFromMatrix(cts, cd, design = ~ condition)
  n_before <- nrow(dds)
  # Near-empty genes can't reach significance; dropping them first reduces the multiple-testing burden
  dds <- dds[rowSums(counts(dds)) >= P$min_total_count, ]
  dds <- DESeq(dds, quiet = TRUE)
  # alpha is the target FDR for DESeq2's independent filtering, so it is set to the DEG cutoff
  res <- results(dds, contrast = c("condition", CMP, REF), alpha = P$padj_cutoff)
  coef <- resultsNames(dds)[2]
  # Shrinkage pulls noisy fold changes from low-count genes toward 0 so they don't dominate the
  # volcano. It changes only the fold changes; p-values still come from the unshrunken Wald test.
  lfc <- if (P$shrinkage == "none") res$log2FoldChange else lfcShrink(dds, coef = coef, type = P$shrinkage, quiet = TRUE)$log2FoldChange
  norm <- counts(dds, normalized = TRUE); colnames(norm) <- paste0(colnames(norm), "_DESeq2norm")
  r <- data.frame(Gene_ID = rownames(res), baseMean = res$baseMean, log2FoldChange = lfc,
                  log2FoldChange_MLE_unshrunken = res$log2FoldChange, Wald_stat = res$stat,
                  pvalue = res$pvalue, padj = res$padj, stringsAsFactors = FALSE) |>
    left_join(clean[, c("Gene_ID", "Gene_Name", "Gene_Biotype")], by = "Gene_ID") |>
    relocate(Gene_Name, Gene_Biotype, .after = Gene_ID) |>
    mutate(DEG_Status = case_when(!is.na(padj) & padj < P$padj_cutoff & log2FoldChange >  FC_CUT ~ cfg$up_label,
                                  !is.na(padj) & padj < P$padj_cutoff & log2FoldChange < -FC_CUT ~ cfg$down_label,
                                  TRUE ~ "NS")) |>
    bind_cols(as.data.frame(norm[rownames(res), , drop = FALSE])) |>
    arrange(padj)
  list(dds = dds, res = r, n_before = n_before)
}

volcano <- function(r, s) {
  pd <- r |> filter(!is.na(padj))
  n_up <- sum(pd$DEG_Status == cfg$up_label); n_dn <- sum(pd$DEG_Status == cfg$down_label)
  hl <- as.character(unlist(P$highlight_genes))
  lab <- bind_rows(pd |> filter(DEG_Status != "NS") |> slice_min(padj, n = P$n_labels, with_ties = FALSE),
                   pd |> filter(Gene_Name %in% hl)) |> distinct(Gene_ID, .keep_all = TRUE)
  ggplot(pd, aes(log2FoldChange, -log10(padj), color = DEG_Status)) +
    geom_point(alpha = 0.6, size = 1.3) +
    geom_hline(yintercept = -log10(P$padj_cutoff), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = c(-FC_CUT, FC_CUT), linetype = "dashed", color = "grey40") +
    geom_point(data = pd |> filter(Gene_Name %in% hl), shape = 21, color = "black", size = 3, stroke = 0.9) +
    geom_text_repel(data = lab, aes(label = Gene_Name), color = "black", size = 3.2, fontface = "bold",
                    max.overlaps = 40, segment.size = 0.25, min.segment.length = 0) +
    scale_color_manual(values = cfg$deg_colors, breaks = names(cfg$deg_colors),
                       labels = c(sprintf("%s (%d)", cfg$up_label, n_up), sprintf("%s (%d)", cfg$down_label, n_dn), "Not significant")) +
    labs(title = paste0("Volcano plot: ", CMP, " vs. ", REF, " - ", s$full_label),
         subtitle = sprintf("%d DEGs (padj < %s & |log2FC| > log2(%s)) of %d genes with an adjusted p-value. Fold change: %s.",
                            n_up + n_dn, P$padj_cutoff, P$fold_change_cutoff, nrow(pd),
                            if (P$shrinkage == "none") "unshrunken MLE" else paste(P$shrinkage, "shrunken")),
         x = sprintf("log2 fold change (%s / %s)", CMP, REF), y = expression(-log[10]~"(adjusted p-value)"), color = NULL) +
    theme_bw(base_size = 13) + theme(legend.position = "top", plot.subtitle = element_text(size = 9.5))
}

DE <- list(); cooks <- list(); summary_rows <- list()
for (s in cfg$sets) {
  log_msg("  ", s$full_label)
  de <- run_deseq(s); r <- de$res; d <- out_dir(cfg, "deg", s$id)
  degs <- r |> filter(DEG_Status != "NS")
  writexl::write_xlsx(setNames(list(degs, degs |> filter(DEG_Status == cfg$up_label), degs |> filter(DEG_Status == cfg$down_label)),
                               c("All_DEGs", "Up", "Down")), file.path(d, paste0("DEG_list_in_volcano_", s$id, ".xlsx")))
  write.csv(degs, file.path(d, paste0("DEG_list_in_volcano_", s$id, ".csv")), row.names = FALSE)
  write.csv(r, deseq_file(cfg, s$id), row.names = FALSE)
  saveRDS(de$dds, file.path(d, paste0("dds_", s$id, ".rds")))
  p <- volcano(r, s)
  ggsave(file.path(d, paste0("Volcano_padj_", s$id, ".png")), p, width = 9, height = 8, dpi = 300)
  ggsave(file.path(d, paste0("Volcano_padj_", s$id, ".pdf")), p, width = 9, height = 8)

  # DESeq2 sets pvalue to NA for genes with an extreme count in one sample (Cook's distance).
  # Counting which sample causes most of these is a quick way to find an outlier sample.
  flagged <- r$Gene_ID[is.na(r$pvalue) & r$baseMean > 0]
  culprit <- if (length(flagged)) colnames(de$dds)[apply(SummarizedExperiment::assays(de$dds)[["cooks"]][flagged, , drop = FALSE], 1, which.max)] else character()
  cooks[[s$id]] <- data.frame(Sample_set = s$id, Sample = s$samples, Outlier_genes_caused = vapply(s$samples, function(x) sum(culprit == x), 0))
  summary_rows[[s$id]] <- data.frame(Sample_set = s$id, Label = s$full_label, Genes_tested = nrow(r),
                                     Genes_with_padj = sum(!is.na(r$padj)), DEGs = nrow(degs),
                                     Up = sum(degs$DEG_Status == cfg$up_label), Down = sum(degs$DEG_Status == cfg$down_label),
                                     Count_outlier_genes = length(flagged))
  for (g in as.character(unlist(P$highlight_genes)))
    if (g %in% r$Gene_Name) with(r[r$Gene_Name == g, ][1, ], log_msg(sprintf("    %s: log2FC %.2f, padj %s, %s", g, log2FoldChange, signif(padj, 3), DEG_Status)))
  DE[[s$id]] <- degs
}
summ <- bind_rows(summary_rows); print(summ, row.names = FALSE)
write.csv(summ, file.path(out_dir(cfg, "deg"), "DEG_summary_all_sample_sets.csv"), row.names = FALSE)
write.csv(bind_rows(cooks), file.path(out_dir(cfg, "deg"), "Cooks_outlier_genes_per_sample.csv"), row.names = FALSE)

# ---- Overlap between sample sets ---------------------------------------------------------
if (length(DE) > 1) {
  ids <- names(DE)
  ov <- lapply(combn(ids, 2, simplify = FALSE), function(p) {
    both <- inner_join(DE[[p[1]]], DE[[p[2]]], by = "Gene_ID", suffix = c("_A", "_B"))
    data.frame(Set_A = p[1], Set_B = p[2], DEGs_A = nrow(DE[[p[1]]]), DEGs_B = nrow(DE[[p[2]]]), Shared = nrow(both),
               Shared_same_direction = sum(both$DEG_Status_A == both$DEG_Status_B))
  }) |> bind_rows()
  wide <- Reduce(function(x, y) full_join(x, y, by = c("Gene_ID", "Gene_Name")),
                 lapply(ids, function(i) DE[[i]] |> transmute(Gene_ID, Gene_Name, !!paste0("LFC_", i) := log2FoldChange,
                                                             !!paste0("Status_", i) := DEG_Status))) |>
    mutate(N_sets_DEG = rowSums(!is.na(across(starts_with("Status_"))))) |> arrange(desc(N_sets_DEG), Gene_Name)
  writexl::write_xlsx(list(Pairwise_overlap = ov, DEG_status_all_sets = wide),
                      file.path(out_dir(cfg, "deg"), "DEG_overlap_between_sample_sets.xlsx"))
  print(ov, row.names = FALSE)
}
log_msg("Step 02 done -> ", out_dir(cfg, "deg"))
