# =========================================================================================
# Step 03b - Custom gene-set panel + GSEA (generalizes the STING / IFN / microglia analysis)
#
#   Rscript R/03b_geneset_gsea.R config/my_config.yaml
#
# Uses the gene sets in geneset_gsea$genesets_file (CSV with columns `set` and `gene`). For every
# sample set:
#   1. a panel table and lollipop plot of each gene's DESeq2 result, grouped by set;
#   2. rank-based GSEA of the sets (genes ranked by the DESeq2 Wald statistic);
#   3. optionally, genome-wide GO GSEA, filtered by geneset_gsea$keyword_regex.
# Needs: step 02.   Outputs: <output_dir>/03b_geneset_gsea/
# =========================================================================================

local({
  here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(here)) here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
  source(file.path(here, "00_utils.R"), local = globalenv())
})
cfg <- load_config(config_path_from_args())
X <- cfg$geneset_gsea
if (!isTRUE(X$enabled)) { log_msg("Step 03b skipped (geneset_gsea$enabled is false)"); quit(save = "no") }
if (is.null(X$genesets_file) || !file.exists(X$genesets_file)) stop("geneset_gsea$genesets_file not found: ", X$genesets_file, call. = FALSE)
use_packages(cran = c("writexl", "dplyr", "ggplot2"), bioc = c("clusterProfiler", "enrichplot", cfg$go$orgdb))
ORGDB <- get(cfg$go$orgdb)
if (!interactive()) pdf(NULL)
log_msg("Step 03b: gene-set GSEA - ", cfg$project_name)

t2g <- read.csv(X$genesets_file, stringsAsFactors = FALSE)
names(t2g) <- tolower(names(t2g))
if (!all(c("set", "gene") %in% names(t2g))) stop("genesets_file needs columns 'set' and 'gene'", call. = FALSE)
t2g <- t2g[, c("set", "gene")] |> distinct()
log_msg("  ", length(unique(t2g$set)), " gene sets, ", nrow(t2g), " genes: ", paste(unique(t2g$set), collapse = "; "))

for (s in cfg$sets) {
  r <- read_deseq(cfg, s$id)
  d1 <- out_dir(cfg, "gsea", s$id, "01_gene_panel"); d2 <- out_dir(cfg, "gsea", s$id, "02_gsea")

  # ---- 1. Panel ----
  panel <- t2g |> rename(Set = set, Gene_Name = gene) |>
    left_join(r |> select(Gene_Name, Gene_ID, baseMean, log2FoldChange, pvalue, padj, DEG_Status), by = "Gene_Name") |>
    group_by(Set, Gene_Name) |> slice_max(coalesce(baseMean, -1), n = 1, with_ties = FALSE) |> ungroup() |>
    mutate(Tested = !is.na(padj),
           DEG_Status = case_when(!is.na(padj) ~ DEG_Status, !is.na(baseMean) ~ "Tested, padj NA (low count)",
                                  TRUE ~ "Not tested (absent or filtered out)"))
  write_both(panel, file.path(d1, paste0("gene_panel_", s$id)))
  pd <- panel |> filter(Tested) |>
    mutate(Gene_Name = factor(Gene_Name, levels = unique(Gene_Name[order(Set, log2FoldChange)])))
  if (nrow(pd)) {
    p <- ggplot(pd, aes(log2FoldChange, Gene_Name, color = DEG_Status)) +
      geom_vline(xintercept = 0, color = "grey50") +
      geom_segment(aes(x = 0, xend = log2FoldChange, yend = Gene_Name), linewidth = 0.6) + geom_point(size = 2.6) +
      scale_color_manual(values = cfg$deg_colors) + facet_grid(Set ~ ., scales = "free_y", space = "free_y") +
      labs(title = paste("Gene-set panel -", s$full_label), x = sprintf("log2 fold change (%s / %s)", cfg$groups$comparison, cfg$groups$reference),
           y = NULL, color = "DEG status") +
      theme_bw(base_size = 11) + theme(strip.text.y = element_text(angle = 0, hjust = 0), legend.position = "top")
    ggsave(file.path(d1, paste0("gene_panel_plot_", s$id, ".png")), p, width = 10, height = max(5, 0.22 * nrow(pd) + 2), dpi = 300)
  }

  # ---- 2. GSEA on the custom sets ----
  # Rank by the Wald statistic rather than fold change: it reflects both the size of a change and
  # how certain it is. If a symbol appears more than once, keep its strongest entry.
  ranked <- r |> filter(!is.na(Wald_stat), !is.na(Gene_Name)) |> group_by(Gene_Name) |>
    slice_max(abs(Wald_stat), n = 1, with_ties = FALSE) |> ungroup() |> arrange(desc(Wald_stat))
  gl <- setNames(ranked$Wald_stat, ranked$Gene_Name)
  set.seed(cfg$seed)
  # eps = 0 lets fgsea estimate very small p-values instead of reporting them at a fixed floor
  gsea <- GSEA(gl, TERM2GENE = t2g, minGSSize = 3, maxGSSize = 500, pvalueCutoff = 1, eps = 0, seed = TRUE)
  gdf <- as.data.frame(gsea) |> arrange(pvalue)
  write_both(gdf, file.path(d2, paste0("GSEA_custom_genesets_", s$id)))
  if (nrow(gdf)) {
    pal <- grDevices::hcl.colors(max(3, nrow(gdf)), "Dark 3")[seq_len(nrow(gdf))]
    pg <- gseaplot2(gsea, geneSetID = gdf$ID, pvalue_table = FALSE, color = pal, title = paste("GSEA: custom gene sets -", s$full_label))
    ggsave(file.path(d2, paste0("GSEA_running_score_", s$id, ".png")), pg, width = 10, height = 7, dpi = 300)
    log_msg("  ", s$id, ": ", paste(sprintf("%s NES %.2f padj %s", gdf$ID, gdf$NES, signif(gdf$p.adjust, 2)), collapse = " | "))
  }

  # ---- 3. Genome-wide GO GSEA, keyword filter ----
  if (isTRUE(X$genome_wide_go_gsea)) {
    em <- suppressMessages(suppressWarnings(bitr(names(gl), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = ORGDB)))
    gle <- gl[em$SYMBOL]; names(gle) <- em$ENTREZID
    gle <- sort(gle[!duplicated(names(gle))], decreasing = TRUE)
    set.seed(cfg$seed)
    gg <- gseGO(gle, OrgDb = ORGDB, ont = cfg$go$ontology, minGSSize = cfg$go$min_gs_size, maxGSSize = cfg$go$max_gs_size,
                pvalueCutoff = 0.05, eps = 0, seed = TRUE)
    gg <- setReadable(gg, OrgDb = ORGDB, keyType = "ENTREZID")
    gdf2 <- as.data.frame(gg)
    rel <- if (!is.null(X$keyword_regex)) gdf2 |> filter(grepl(X$keyword_regex, Description, ignore.case = TRUE)) |> arrange(pvalue) else gdf2[0, ]
    writexl::write_xlsx(list(All_significant = gdf2, Keyword_terms = rel), file.path(d2, paste0("GSEA_GO_genomewide_", s$id, ".xlsx")))
    log_msg(sprintf("    genome-wide GO GSEA: %d significant terms, %d keyword matches (%d with negative NES)",
                    nrow(gdf2), nrow(rel), sum(rel$NES < 0)))
  }
}
log_msg("Step 03b done -> ", out_dir(cfg, "gsea"))
