# =========================================================================================
# prepare_GSE75246.R - build the example counts table from GEO
#
#   Rscript example_data/prepare_GSE75246.R
#
# Source: Srinivasan K et al. (2016) "Untangling the brain's neuroinflammatory and
# neurodegenerative transcriptional responses." Nat Commun 7:11295. doi:10.1038/ncomms11295
# GEO: GSE75246 (CC BY). Adult mice given LPS or saline i.p.; 24 h later microglia, astrocytes
# and neurons were FACS-sorted from the brain and RNA-sequenced (n = 4-5 per group).
#
# Each GEO sample file has three columns: ID_REF (Entrez Gene ID), VALUE (size-factor-adjusted
# RPKM) and count (uniquely aligned reads). This script downloads all 28 files, keeps the raw
# counts, adds gene symbols from org.Mm.eg.db, and writes:
#   example_data/GSE75246_counts.csv       one row per gene, one <sample>_count column per sample
#   example_data/GSE75246_sample_info.csv  sample id, GEO accession, cell type, treatment
# =========================================================================================

here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
for (p in c("org.Mm.eg.db", "AnnotationDbi"))
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)

# ---- Sample list from the GEO series record ----------------------------------------------
soft <- readLines("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75246&targ=gsm&form=text&view=brief", warn = FALSE)
gsm   <- sub("^\\^SAMPLE = ", "", grep("^\\^SAMPLE = ", soft, value = TRUE))
title <- sub("^!Sample_title = ", "", grep("^!Sample_title = ", soft, value = TRUE))
url   <- sub("^!Sample_supplementary_file_1 = ", "", grep("^!Sample_supplementary_file_1 = ", soft, value = TRUE))
stopifnot(length(gsm) == 28, length(title) == 28, length(url) == 28)

parts <- do.call(rbind, strsplit(title, " - "))                 # "sample 1 - microglia - lps"
info <- data.frame(GEO = gsm, Title = title,
                   Cell_type = c(microglia = "Microglia", astrocyte = "Astrocyte", neuron = "Neuron")[trimws(parts[, 2])],
                   Treatment = ifelse(trimws(parts[, 3]) == "lps", "LPS", "Saline"),
                   URL = sub("^ftp://", "https://", url), stringsAsFactors = FALSE)
info <- info[order(info$Cell_type, info$Treatment, info$GEO), ]
prefix <- c(Microglia = "MG", Astrocyte = "AS", Neuron = "NE")[info$Cell_type]
info$Sample <- ave(paste(prefix, info$Treatment, sep = "_"), prefix, info$Treatment, FUN = function(x) paste0(x, "_", seq_along(x)))

# ---- Download and merge the per-sample count columns ---------------------------------------
tmp <- file.path(tempdir(), "GSE75246"); dir.create(tmp, showWarnings = FALSE)
counts <- NULL
for (i in seq_len(nrow(info))) {
  f <- file.path(tmp, basename(info$URL[i]))
  if (!file.exists(f)) download.file(info$URL[i], f, mode = "wb", quiet = TRUE)
  # Files start with "^SAMPLE=..." and "#" description lines; the table begins at "ID_REF"
  ln <- readLines(gzfile(f), warn = FALSE)
  x <- read.delim(text = ln[grep("^ID_REF", ln)[1]:length(ln)], check.names = FALSE)[, c("ID_REF", "count")]
  names(x) <- c("Gene_ID", paste0(info$Sample[i], "_count"))
  counts <- if (is.null(counts)) x else merge(counts, x, by = "Gene_ID", all = TRUE)
  cat(sprintf("%-14s %-11s %d genes\n", info$Sample[i], info$GEO[i], nrow(x)))
}
cnt_cols <- grep("_count$", names(counts))
counts[, cnt_cols][is.na(counts[, cnt_cols])] <- 0
stopifnot(all(as.matrix(counts[, cnt_cols]) == round(as.matrix(counts[, cnt_cols]))))

# ---- Gene symbols (Entrez -> symbol) -------------------------------------------------------
sym <- suppressMessages(AnnotationDbi::mapIds(org.Mm.eg.db::org.Mm.eg.db, keys = as.character(counts$Gene_ID),
                                              column = "SYMBOL", keytype = "ENTREZID", multiVals = "first"))
counts$Gene_Name <- unname(sym)
counts <- counts[, c("Gene_ID", "Gene_Name", names(counts)[cnt_cols])]
counts <- counts[order(as.numeric(counts$Gene_ID)), ]
cat(sprintf("\n%d genes; %d with a current gene symbol\n", nrow(counts), sum(!is.na(counts$Gene_Name))))

write.csv(counts, file.path(here, "GSE75246_counts.csv"), row.names = FALSE)
write.csv(info[, c("Sample", "GEO", "Cell_type", "Treatment", "Title")], file.path(here, "GSE75246_sample_info.csv"), row.names = FALSE)
cat("Wrote GSE75246_counts.csv and GSE75246_sample_info.csv to", here, "\n")
