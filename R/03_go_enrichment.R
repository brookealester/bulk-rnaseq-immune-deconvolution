# =========================================================================================
# Step 03 - GO over-representation: GO circle + Kerr et al. 2025 Fig. 2E-style plot
#
#   Rscript R/03_go_enrichment.R config/my_config.yaml
#
# For every sample set: clusterProfiler::enrichGO (hypergeometric = one-sided Fisher) on all,
# up and down DEGs against a background of all genes DESeq2 tested. Writes significant-term
# tables, a GO circle of the top non-redundant terms (names + IDs), and a plot of every tested
# term ranked by p (circle size = term size, color = odds ratio), one panel per direction.
# Needs: step 02.   Outputs: <output_dir>/03_go/
# =========================================================================================

local({
  here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(here)) here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
  source(file.path(here, "00_utils.R"), local = globalenv())
})
cfg <- load_config(config_path_from_args())
G <- cfg$go
use_packages(cran = c("writexl", "dplyr", "ggplot2", "ggrepel", "GOplot", "gridExtra"),
             bioc = c("clusterProfiler", "enrichplot", G$orgdb))
ORGDB <- get(G$orgdb)
if (!interactive()) pdf(NULL)
log_msg("Step 03: GO enrichment - ", cfg$project_name)
P <- cfg$deseq2

sym2entrez <- function(sym) suppressMessages(suppressWarnings(
  bitr(unique(na.omit(sym)), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = ORGDB)))

# GeneRatio is k/n (DEGs in the term / DEGs mapped) and BgRatio is M/N (term genes / background).
# The odds ratio from that 2x2 table colors the ranked-term plot.
odds_ratio <- function(gene_ratio, bg_ratio) {
  g <- do.call(rbind, strsplit(gene_ratio, "/")); b <- do.call(rbind, strsplit(bg_ratio, "/"))
  k <- as.numeric(g[, 1]); n <- as.numeric(g[, 2]); M <- as.numeric(b[, 1]); N <- as.numeric(b[, 2])
  (k * (N - M - n + k)) / ((n - k) * (M - k))
}

run_go <- function(r) {
  tested <- r |> filter(!is.na(padj))
  # Background = the genes DESeq2 actually tested. The whole genome would inflate enrichment
  # for anything that is simply expressed in this tissue.
  univ <- sym2entrez(tested$Gene_Name)$ENTREZID
  ids <- list(All  = sym2entrez(tested$Gene_Name[tested$DEG_Status != "NS"])$ENTREZID,
              Up   = sym2entrez(tested$Gene_Name[tested$DEG_Status == cfg$up_label])$ENTREZID,
              Down = sym2entrez(tested$Gene_Name[tested$DEG_Status == cfg$down_label])$ENTREZID)
  ego <- function(g, ont = G$ontology, p = 0.05, q = 0.2)
    if (length(g) < 3) NULL else enrichGO(g, universe = univ, OrgDb = ORGDB, ont = ont, pAdjustMethod = "BH",
                                          pvalueCutoff = p, qvalueCutoff = q, minGSSize = G$min_gs_size,
                                          maxGSSize = G$max_gs_size, readable = TRUE)
  # full_up / full_down use p = q = 1 to keep every tested term for the ranked plot
  out <- list(all = ego(ids$All), allont = ego(ids$All, ont = "ALL"), up = ego(ids$Up), down = ego(ids$Down),
              full_up = ego(ids$Up, p = 1, q = 1), full_down = ego(ids$Down, p = 1, q = 1),
              n_mapped = sapply(ids, length), n_universe = length(univ))
  # simplify() merges near-duplicate GO terms so the circle shows distinct processes
  out$simpl <- if (!is.null(out$all) && nrow(as.data.frame(out$all)) > 1 && G$ontology != "ALL")
    clusterProfiler::simplify(out$all, cutoff = G$simplify_cutoff, by = "p.adjust", select_fun = min) else out$all
  out
}

# GOplot::GOCircle labels wedges with GO IDs only; this keeps its circle, replaces the labels
# with "term name / GO ID", turns lower-half labels upright, and adds the ID/name table.
draw_go_circle <- function(circ, terms, rad2 = 3, wrap = 17, label_size = 3.0) {
  set.seed(cfg$seed)
  p <- GOCircle(circ, nsub = nrow(terms), rad1 = 2, rad2 = rad2, table.legend = FALSE,
                zsc.col = c("#d7301f", "white", "#2166ac"), lfc.col = c("#d7301f", "#2166ac"))
  p$layers <- p$layers[!vapply(p$layers, function(l) inherits(l$geom, "GeomText"), logical(1))]
  N <- nrow(terms); w <- 10 / N - 0.2
  ctr <- seq(0, 10 - 10 / N, length.out = N) + w / 2
  ang <- 360 - ctr * 36; flip <- ang > 90 & ang < 270; ang[flip] <- ang[flip] - 180
  lab <- paste0(vapply(terms$term, function(t) paste(strwrap(t, wrap), collapse = "\n"), ""), "\n", terms$ID)
  p <- p + geom_text(data = data.frame(x = ctr, y = rad2 + 2.05, label = lab, angle = ang),
                     aes(x = x, y = y, label = label, angle = angle), size = label_size, fontface = "bold", lineheight = 0.85) +
    scale_y_continuous(limits = c(1, rad2 + 3.1)) +
    theme(plot.background = element_rect(fill = "white", colour = NA), panel.background = element_rect(fill = "white", colour = NA))
  gridExtra::arrangeGrob(p, GOplot:::draw_table(terms), ncol = 2, widths = c(1.6, 1))
}

go_circle <- function(go, r) {
  top <- as.data.frame(go$simpl) |> arrange(p.adjust) |> slice_head(n = G$circle_n_terms)
  if (nrow(top) < 2) return(NULL)
  terms <- data.frame(category = G$ontology, ID = top$ID, term = top$Description, adj_pval = top$p.adjust,
                      genes = gsub("/", ", ", top$geneID))
  genes <- r |> filter(DEG_Status != "NS", !is.na(Gene_Name)) |> group_by(Gene_Name) |>
    slice_min(padj, n = 1, with_ties = FALSE) |> ungroup() |> transmute(ID = Gene_Name, logFC = log2FoldChange) |> as.data.frame()
  circ <- circle_dat(terms, genes)
  list(circ = circ, terms = top, plot = draw_go_circle(circ, terms))
}

kerr_table <- function(go) {
  f <- function(x, lab) if (is.null(x)) NULL else as.data.frame(x) |>
    mutate(Direction = lab, OddsRatio = odds_ratio(GeneRatio, BgRatio),
           TermSize = as.numeric(sub("/.*", "", BgRatio)), neglog10p = -log10(pvalue)) |>
    arrange(neglog10p) |> mutate(Rank = row_number())
  bind_rows(f(go$full_up, paste(cfg$up_label, "DEGs")), f(go$full_down, paste(cfg$down_label, "DEGs")))
}

kerr_plot <- function(kt, go, s) {
  sig <- kt$OddsRatio[kt$pvalue < G$kerr_p_line & is.finite(kt$OddsRatio)]
  cap <- if (length(sig)) ceiling(quantile(sig, 0.95)) else 4
  if (!is.finite(cap) || cap < 2) cap <- 4
  lv <- c(paste(cfg$up_label, "DEGs"), paste(cfg$down_label, "DEGs"))
  strip <- setNames(c(sprintf("%s DEGs (n = %d mapped)", cfg$up_label, go$n_mapped[["Up"]]),
                      sprintf("%s DEGs (n = %d mapped)", cfg$down_label, go$n_mapped[["Down"]])), lv)
  kt <- kt |> mutate(Direction = factor(Direction, levels = lv))
  lab <- kt |> group_by(Direction) |> slice_max(neglog10p, n = G$kerr_n_labels, with_ties = FALSE) |> ungroup() |>
    mutate(lab = ifelse(nchar(Description) > 45, paste0(substr(Description, 1, 43), "..."), Description))
  ggplot(kt, aes(Rank, neglog10p)) +
    geom_hline(yintercept = -log10(G$kerr_p_line), linetype = "dashed", color = "grey50", linewidth = 0.4) +
    geom_point(aes(size = TermSize, fill = pmin(OddsRatio, cap)), shape = 21, color = "grey25", stroke = 0.25, alpha = 0.85) +
    geom_text_repel(data = lab, aes(label = lab), size = 2.9, max.overlaps = 50, nudge_x = -40, direction = "y",
                    hjust = 1, segment.size = 0.25, segment.color = "grey30", min.segment.length = 0, box.padding = 0.3) +
    facet_wrap(~ Direction, scales = "free_x", labeller = labeller(Direction = strip)) +
    scale_fill_gradient(low = "white", high = "#e41a1c", limits = c(0, cap), name = paste0("Odds ratio\n(capped at ", cap, ")")) +
    scale_size_continuous(range = c(0.8, 6), breaks = c(100, 200, 300, 400, 500), name = "# Genes\n(term size)") +
    labs(title = paste0("GO ", G$ontology, " enrichment of DEGs - ", s$full_label),
         subtitle = sprintf("Every tested term, ordered by significance (style of Kerr et al. 2025, J Neuroinflammation, Fig. 2E). Dashed line: p = %s.", G$kerr_p_line),
         x = "GO terms (ranked by p-value)", y = expression(-log[10]~"(p-value)")) +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_blank(), strip.text = element_text(size = 11), plot.subtitle = element_text(size = 9))
}

df_or_empty <- function(x) if (is.null(x)) data.frame() else as.data.frame(x)
for (s in cfg$sets) {
  r <- read_deseq(cfg, s$id); d <- out_dir(cfg, "go", s$id)
  go <- run_go(r)
  log_msg(sprintf("  %s: %d significant terms (all DEGs), %d up, %d down", s$full_label,
                  nrow(df_or_empty(go$all)), nrow(df_or_empty(go$up)), nrow(df_or_empty(go$down))))
  writexl::write_xlsx(list(allDEGs = df_or_empty(go$all), allDEGs_simplified = df_or_empty(go$simpl),
                           Up = df_or_empty(go$up), Down = df_or_empty(go$down), allDEGs_BP_CC_MF = df_or_empty(go$allont)),
                      file.path(d, paste0("GO_enrichment_significant_terms_", s$id, ".xlsx")))
  write.csv(df_or_empty(go$all), file.path(d, paste0("GO_allDEGs_", s$id, ".csv")), row.names = FALSE)

  gc <- go_circle(go, r)
  if (!is.null(gc)) {
    write.csv(gc$terms, file.path(d, paste0("GOCircle_terms_plotted_", s$id, ".csv")), row.names = FALSE)
    write.csv(gc$circ, file.path(d, paste0("GOCircle_gene_level_data_", s$id, ".csv")), row.names = FALSE)
    png(file.path(d, paste0("GOCircle_top_terms_", s$id, ".png")), width = 14, height = 8, units = "in", res = 300); grid::grid.draw(gc$plot); dev.off()
    pdf(file.path(d, paste0("GOCircle_top_terms_", s$id, ".pdf")), width = 14, height = 8); grid::grid.draw(gc$plot); dev.off()
  } else log_msg("    fewer than 2 significant terms - GO circle skipped")

  kt <- kerr_table(go)
  if (nrow(kt)) {
    writexl::write_xlsx(kt, file.path(d, paste0("GO_KerrStyle_all_tested_terms_", s$id, ".xlsx")))
    pk <- kerr_plot(kt, go, s)
    ggsave(file.path(d, paste0("GO_KerrStyle_", s$id, ".png")), pk, width = 13, height = 7, dpi = 300)
    ggsave(file.path(d, paste0("GO_KerrStyle_", s$id, ".pdf")), pk, width = 13, height = 7)
  }
}
log_msg("Step 03 done -> ", out_dir(cfg, "go"))
