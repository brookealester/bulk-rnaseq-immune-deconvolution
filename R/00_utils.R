# =========================================================================================
# 00_utils.R - shared helpers for every pipeline step
#
# Each step script sources this file, then calls load_config() with the path given on the
# command line. Nothing here is dataset-specific: everything comes from the config file.
# =========================================================================================

# ---- Packages ---------------------------------------------------------------------------
use_packages <- function(cran = character(), bioc = character(), github = character()) {
  for (p in cran) if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
  if (length(bioc) && !requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  for (p in bioc) if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)
  if (length(github) && !requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes", repos = "https://cloud.r-project.org")
  for (repo in names(github)) if (!requireNamespace(github[[repo]], quietly = TRUE))
    remotes::install_github(repo, upgrade = "never")
  suppressPackageStartupMessages(for (p in c(cran, bioc, unname(github))) library(p, character.only = TRUE))
  # Bioconductor packages mask several dplyr verbs; always mean dplyr's.
  if ("dplyr" %in% cran) {
    assign("select", dplyr::select, envir = globalenv()); assign("filter", dplyr::filter, envir = globalenv())
    assign("count", dplyr::count, envir = globalenv()); assign("rename", dplyr::rename, envir = globalenv())
    assign("slice", dplyr::slice, envir = globalenv()); assign("desc", dplyr::desc, envir = globalenv())
  }
  invisible(TRUE)
}

# ---- Config -----------------------------------------------------------------------------
# Defaults for every optional setting. Anything in the user's YAML overrides these.
CONFIG_DEFAULTS <- list(
  project_name = "RNA-seq analysis",
  output_dir   = "results",
  seed         = 42,
  input = list(sheet = 1, biotype_column = NULL, normalized_count_column = NULL),
  gene_filters = list(remove_blank_names = TRUE, patterns = list()),
  qc = list(enabled = TRUE, pca_top_genes = 500),
  deseq2 = list(min_total_count = 10, padj_cutoff = 0.05, fold_change_cutoff = 1.5,
                shrinkage = "apeglm", highlight_genes = character(), n_labels = 20),
  go = list(enabled = TRUE, orgdb = "org.Mm.eg.db", ontology = "BP", min_gs_size = 10,
            max_gs_size = 500, simplify_cutoff = 0.7, circle_n_terms = 10,
            kerr_n_labels = 8, kerr_p_line = 0.001),
  geneset_gsea = list(enabled = FALSE, genesets_file = NULL, genome_wide_go_gsea = TRUE,
                      keyword_regex = NULL),
  deconvolution = list(enabled = FALSE, methods = c("mMCPcounter", "seqImmuCC"),
                       mmcp_genome = "GCRm38", seqimmucc_use_unfiltered_genes = TRUE,
                       attribution_genes = character(), permutations = 9999)
)

merge_defaults <- function(x, d) {
  for (n in names(d)) {
    if (is.null(x[[n]])) x[n] <- list(d[[n]])
    else if (is.list(d[[n]]) && length(d[[n]]) && !is.null(names(d[[n]])) && is.list(x[[n]]))
      x[[n]] <- merge_defaults(x[[n]], d[[n]])
  }
  x
}

# Reads the YAML, fills defaults, resolves paths relative to the config file, validates.
load_config <- function(path) {
  if (missing(path) || is.na(path) || !nzchar(path)) stop("Usage: Rscript <step>.R path/to/config.yaml")
  path <- normalizePath(path, mustWork = TRUE)
  cfg <- merge_defaults(yaml::read_yaml(path), CONFIG_DEFAULTS)
  base <- dirname(path)
  abs_path <- function(p) if (is.null(p)) NULL else if (grepl("^([A-Za-z]:|/|~)", p)) normalizePath(p, mustWork = FALSE) else normalizePath(file.path(base, p), mustWork = FALSE)
  cfg$config_file <- path
  cfg$input$counts_file <- abs_path(cfg$input$counts_file)
  cfg$output_dir <- abs_path(cfg$output_dir)
  if (!is.null(cfg$geneset_gsea$genesets_file)) cfg$geneset_gsea$genesets_file <- abs_path(cfg$geneset_gsea$genesets_file)

  # --- validation: fail early with a readable message ---
  need <- function(ok, msg) if (!isTRUE(ok)) stop("Config problem: ", msg, call. = FALSE)
  need(file.exists(cfg$input$counts_file), paste("counts_file not found:", cfg$input$counts_file))
  for (k in c("gene_id_column", "gene_name_column", "raw_count_column"))
    need(!is.null(cfg$input[[k]]), paste0("input$", k, " is required"))
  need(grepl("{sample}", cfg$input$raw_count_column, fixed = TRUE), "raw_count_column must contain {sample}")
  need(!is.null(cfg$groups$reference) && !is.null(cfg$groups$comparison), "groups$reference and groups$comparison are required")
  need(length(cfg$samples) >= 4, "at least 4 samples are required")
  cfg$sample_table <- data.frame(
    sample = vapply(cfg$samples, function(s) as.character(s$id), ""),
    group  = vapply(cfg$samples, function(s) as.character(s$group), ""), stringsAsFactors = FALSE)
  need(!anyDuplicated(cfg$sample_table$sample), "sample ids must be unique")
  need(all(cfg$sample_table$group %in% c(cfg$groups$reference, cfg$groups$comparison)),
       "every sample's group must be groups$reference or groups$comparison")
  if (is.null(cfg$sample_sets)) cfg$sample_sets <- list(list(id = "AllSamples", label = "All samples", exclude = list()))
  cfg$sets <- lapply(cfg$sample_sets, function(ss) {
    excl <- as.character(unlist(ss$exclude))
    need(all(excl %in% cfg$sample_table$sample), paste0("sample set '", ss$id, "' excludes unknown sample(s): ", paste(setdiff(excl, cfg$sample_table$sample), collapse = ", ")))
    st <- cfg$sample_table[!cfg$sample_table$sample %in% excl, ]
    ref <- st$sample[st$group == cfg$groups$reference]; cmp <- st$sample[st$group == cfg$groups$comparison]
    need(length(ref) >= 2 && length(cmp) >= 2, paste0("sample set '", ss$id, "' needs at least 2 samples per group"))
    list(id = ss$id, label = if (is.null(ss$label)) ss$id else ss$label, exclude = excl,
         ref = ref, cmp = cmp, samples = c(ref, cmp),
         full_label = sprintf("%s (%s n=%d, %s n=%d)", if (is.null(ss$label)) ss$id else ss$label,
                              cfg$groups$reference, length(ref), cfg$groups$comparison, length(cmp)))
  })
  names(cfg$sets) <- vapply(cfg$sets, `[[`, "", "id")
  need(!anyDuplicated(names(cfg$sets)), "sample_set ids must be unique")

  if (is.null(cfg$groups$colors)) cfg$groups$colors <- list()
  cols <- c(unlist(cfg$groups$colors))
  if (!cfg$groups$reference %in% names(cols)) cols[cfg$groups$reference] <- "#2166ac"
  if (!cfg$groups$comparison %in% names(cols)) cols[cfg$groups$comparison] <- "#d7301f"
  cfg$group_colors <- cols[c(cfg$groups$reference, cfg$groups$comparison)]
  cfg$up_label   <- paste("Up in", cfg$groups$comparison)
  cfg$down_label <- paste("Down in", cfg$groups$comparison)
  cfg$deg_colors <- setNames(c("#d7301f", "#2166ac", "grey75"), c(cfg$up_label, cfg$down_label, "NS"))
  set.seed(cfg$seed)
  cfg
}

config_path_from_args <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a)) a[1] else if (exists("CONFIG_FILE", envir = globalenv())) get("CONFIG_FILE", envir = globalenv()) else NA
}

# ---- Paths --------------------------------------------------------------------------------
STEP_DIRS <- c(clean = "01_cleaning", deg = "02_deg", go = "03_go", gsea = "03b_geneset_gsea", decon = "04_deconvolution")
out_dir <- function(cfg, step, ...) {
  d <- file.path(cfg$output_dir, STEP_DIRS[[step]], ...)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  # Windows refuses paths over 260 characters unless long paths are enabled; output files sit
  # up to ~60 characters below these folders.
  if (.Platform$OS.type == "windows" && nchar(normalizePath(d, mustWork = FALSE)) > 195)
    warning("Output path is ", nchar(d), " characters long; Windows may fail to write files deeper than 260. ",
            "Use a shorter output_dir (e.g. C:/rnaseq_results).", call. = FALSE)
  d
}
log_msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# ---- Input --------------------------------------------------------------------------------
# Reads the counts table (.xlsx/.xls, .csv or .tsv/.txt) and returns a data frame with the
# standard columns Gene_ID, Gene_Name, Gene_Biotype, <sample>_raw, <sample>_norm.
read_input_counts <- function(cfg) {
  f <- cfg$input$counts_file; ext <- tolower(tools::file_ext(f))
  raw <- if (ext %in% c("xlsx", "xls")) as.data.frame(readxl::read_excel(f, sheet = cfg$input$sheet))
         else if (ext == "csv") read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
         else read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
  col <- function(tmpl, s) gsub("{sample}", s, tmpl, fixed = TRUE)
  smp <- cfg$sample_table$sample
  raw_cols <- vapply(smp, function(s) col(cfg$input$raw_count_column, s), "")
  miss <- setdiff(c(cfg$input$gene_id_column, cfg$input$gene_name_column, raw_cols), names(raw))
  if (length(miss)) stop("Columns not found in counts file: ", paste(miss, collapse = ", "), call. = FALSE)
  out <- data.frame(Gene_ID = as.character(raw[[cfg$input$gene_id_column]]),
                    Gene_Name = as.character(raw[[cfg$input$gene_name_column]]),
                    Gene_Biotype = if (!is.null(cfg$input$biotype_column)) as.character(raw[[cfg$input$biotype_column]]) else NA_character_,
                    stringsAsFactors = FALSE)
  rc <- as.matrix(raw[, raw_cols]); storage.mode(rc) <- "numeric"
  if (any(rc != round(rc), na.rm = TRUE)) stop("Raw count columns must contain whole numbers (un-normalized counts).", call. = FALSE)
  colnames(rc) <- paste0(smp, "_raw")
  if (!is.null(cfg$input$normalized_count_column)) {
    norm_cols <- vapply(smp, function(s) col(cfg$input$normalized_count_column, s), "")
    miss <- setdiff(norm_cols, names(raw))
    if (length(miss)) stop("Normalized columns not found: ", paste(miss, collapse = ", "), call. = FALSE)
    nc <- as.matrix(raw[, norm_cols]); storage.mode(nc) <- "numeric"
    attr(out, "normalized_source") <- "supplied in the input file"
  } else {
    # No normalized counts supplied: DESeq2 median-of-ratios normalization on all samples
    m <- round(rc); colnames(m) <- smp
    dds <- DESeq2::DESeqDataSetFromMatrix(m, data.frame(row.names = smp, x = rep(1, length(smp))), design = ~ 1)
    nc <- DESeq2::counts(DESeq2::estimateSizeFactors(dds), normalized = TRUE)
    attr(out, "normalized_source") <- "computed with DESeq2 size factors from all samples"
  }
  colnames(nc) <- paste0(smp, "_norm")
  out <- cbind(out, rc, nc)
  attr(out, "normalized_source") <- attr(out, "normalized_source")
  out
}

# Symbol x sample matrix of normalized counts, duplicate symbols summed
expr_by_symbol <- function(df, samples) {
  df <- df[!is.na(df$Gene_Name) & trimws(df$Gene_Name) != "", ]
  m <- rowsum(as.matrix(df[, paste0(samples, "_norm")]), group = df$Gene_Name, reorder = TRUE)
  colnames(m) <- samples
  m
}

# Gene IDs/names must stay text even when they look numeric (e.g. Entrez IDs)
ID_COLS <- c(Gene_ID = "character", Gene_Name = "character", Gene_Biotype = "character")
cleaned_file <- function(cfg) file.path(out_dir(cfg, "clean"), "cleaned_counts_all_samples.csv")
read_cleaned <- function(cfg) {
  f <- cleaned_file(cfg)
  if (!file.exists(f)) stop("Run step 01 first (missing ", f, ")", call. = FALSE)
  read.csv(f, stringsAsFactors = FALSE, check.names = FALSE, colClasses = ID_COLS)
}
deseq_file <- function(cfg, set_id) file.path(out_dir(cfg, "deg", set_id), paste0("DESeq2_full_results_", set_id, ".csv"))
read_deseq <- function(cfg, set_id) {
  f <- deseq_file(cfg, set_id)
  if (!file.exists(f)) stop("Run step 02 first (missing ", f, ")", call. = FALSE)
  read.csv(f, stringsAsFactors = FALSE, check.names = FALSE, colClasses = ID_COLS)
}

write_both <- function(df, path_no_ext) {
  writexl::write_xlsx(df, paste0(path_no_ext, ".xlsx"))
  write.csv(if (is.data.frame(df)) df else df[[1]], paste0(path_no_ext, ".csv"), row.names = FALSE)
}
