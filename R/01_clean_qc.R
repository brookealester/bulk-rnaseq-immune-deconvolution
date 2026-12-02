# =========================================================================================
# Step 01 - Gene cleaning and sample QC
#
#   Rscript R/01_clean_qc.R config/my_config.yaml
#
# Reads the counts table, removes genes matching the config's gene_filters, writes one cleaned
# table (all samples) plus one per sample set, and (if qc$enabled) runs a group-blind PCA and
# sample-distance heatmap on all samples to help spot outliers.
# Outputs: <output_dir>/01_cleaning/
# =========================================================================================

local({
  here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(here)) here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
  source(file.path(here, "00_utils.R"), local = globalenv())
})
cfg <- load_config(config_path_from_args())
use_packages(cran = c("readxl", "writexl", "dplyr", "ggplot2", "ggrepel", "pheatmap", "RColorBrewer"),
             bioc = c("DESeq2"))
if (!interactive()) pdf(NULL)
log_msg("Step 01: cleaning - ", cfg$project_name)

# ---- 1. Read and filter genes ------------------------------------------------------------
df <- read_input_counts(cfg)
nm <- df$Gene_Name
report <- data.frame(Step = "Starting genes", N = nrow(df))
removed <- rep(FALSE, nrow(df))

if (isTRUE(cfg$gene_filters$remove_blank_names)) {
  hit <- is.na(nm) | trimws(nm) == "" | tolower(trimws(nm)) %in% c("nan", "na")
  report <- rbind(report, data.frame(Step = "Removed: blank/NA gene name", N = sum(hit & !removed)))
  removed <- removed | hit
}
# Filters run in order, so each gene is counted under the first rule it matches
for (f in cfg$gene_filters$patterns) {
  hit <- !is.na(nm) & grepl(f$regex, nm, perl = TRUE)
  report <- rbind(report, data.frame(Step = sprintf("Removed: %s (regex %s)", f$name, f$regex), N = sum(hit & !removed)))
  removed <- removed | hit
}
report <- rbind(report, data.frame(Step = c("Total removed", "Genes kept"), N = c(sum(removed), sum(!removed))))
clean <- df[!removed, ]
print(report, row.names = FALSE)

d <- out_dir(cfg, "clean")
write.csv(clean, cleaned_file(cfg), row.names = FALSE)
writeLines(c(paste("Gene cleaning report -", cfg$project_name), "",
             paste0(format(report$Step, width = 60), report$N), "",
             paste("Normalized counts:", attr(df, "normalized_source"))),
           file.path(d, "cleaning_report.txt"))

for (s in cfg$sets) {
  keep <- c("Gene_ID", "Gene_Name", "Gene_Biotype", paste0(s$samples, "_raw"), paste0(s$samples, "_norm"))
  sd <- out_dir(cfg, "clean", s$id)
  writexl::write_xlsx(list(Cleaned_Genes = clean[, keep],
                           Sample_Info = data.frame(Sample = s$samples, Group = c(rep(cfg$groups$reference, length(s$ref)), rep(cfg$groups$comparison, length(s$cmp)))),
                           Cleaning_Report = report),
                      file.path(sd, paste0("cleaned_counts_", s$id, ".xlsx")))
  log_msg("  wrote ", s$full_label)
}

# ---- 2. Sample QC on all samples (blind to group) -----------------------------------------
if (isTRUE(cfg$qc$enabled)) {
  qd <- out_dir(cfg, "clean", "qc")
  smp <- cfg$sample_table$sample
  # DESeq2 needs integer counts; some count tables store them as decimals
  cts <- round(as.matrix(clean[, paste0(smp, "_raw")])); colnames(cts) <- smp; rownames(cts) <- clean$Gene_ID
  cd <- data.frame(row.names = smp, Group = factor(cfg$sample_table$group, levels = c(cfg$groups$reference, cfg$groups$comparison)))
  dds <- DESeq2::DESeqDataSetFromMatrix(cts, cd, design = ~ Group)
  dds <- dds[rowSums(DESeq2::counts(dds)) >= cfg$deseq2$min_total_count, ]
  # VST is the usual choice and is fast; rlog behaves better with very few samples or genes.
  # blind = TRUE ignores the group labels, so the QC view can't be pulled toward the expected split.
  vsd <- if (ncol(dds) >= 4 && nrow(dds) > 1000) DESeq2::vst(dds, blind = TRUE) else DESeq2::rlog(dds, blind = TRUE)
  pca <- DESeq2::plotPCA(vsd, intgroup = "Group", ntop = cfg$qc$pca_top_genes, returnData = TRUE)
  pv <- round(100 * attr(pca, "percentVar"), 1)
  p <- ggplot(pca, aes(PC1, PC2, color = Group, label = name)) + geom_point(size = 4) +
    geom_text_repel(show.legend = FALSE, size = 4.5) + scale_color_manual(values = cfg$group_colors) +
    labs(title = "Sample PCA, all samples (gene level)",
         subtitle = paste0("VST expression, ", cfg$qc$pca_top_genes, " most variable genes; blind to group"),
         x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) + theme_bw(base_size = 12)
  ggsave(file.path(qd, "QC_PCA_all_samples.png"), p, width = 7, height = 6, dpi = 300)

  # Distances use every VST gene, not only the PCA genes, as a second view of outliers
  dm <- as.matrix(dist(t(SummarizedExperiment::assay(vsd))))
  ann <- data.frame(Group = cd$Group, row.names = smp)
  pheatmap(dm, annotation_col = ann, annotation_row = ann, annotation_colors = list(Group = cfg$group_colors),
           color = colorRampPalette(rev(brewer.pal(9, "Blues")))(100), display_numbers = TRUE,
           number_format = "%.0f", fontsize_number = 7, main = "Sample-to-sample distance (VST)",
           filename = file.path(qd, "QC_sample_distance_heatmap.png"), width = 7, height = 6)
  qc <- lapply(smp, function(x) {
    g <- as.character(cd[x, "Group"]); own <- setdiff(smp[cd$Group == g], x); oth <- smp[cd$Group != g]
    data.frame(Sample = x, Group = g, PC1 = pca[x, "PC1"], PC2 = pca[x, "PC2"],
               Mean_dist_own_group = mean(dm[x, own]), Mean_dist_other_group = mean(dm[x, oth]))
  }) |> do.call(what = rbind)
  # A ratio near or above 1 means a sample is about as close to the other group as to its own
  qc$Ratio_own_over_other <- qc$Mean_dist_own_group / qc$Mean_dist_other_group
  write.csv(qc, file.path(qd, "QC_sample_distances.csv"), row.names = FALSE)
  print(qc, row.names = FALSE, digits = 3)
}
log_msg("Step 01 done -> ", out_dir(cfg, "clean"))
