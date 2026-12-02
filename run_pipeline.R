# =========================================================================================
# run_pipeline.R - run all steps (or a chosen subset) from one config file
#
#   Rscript run_pipeline.R config/my_config.yaml              # all steps
#   Rscript run_pipeline.R config/my_config.yaml 02 03        # only steps 02 and 03
#
# Steps: 01 clean + QC | 02 DESeq2 + volcano | 03 GO | 03b gene-set GSEA | 04 deconvolution
# Each step reads the previous step's saved outputs, so any step can be re-run alone.
# =========================================================================================

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Usage: Rscript run_pipeline.R path/to/config.yaml [steps...]")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
steps <- c("01" = "01_clean_qc.R", "02" = "02_deseq2_volcano.R", "03" = "03_go_enrichment.R",
           "03b" = "03b_geneset_gsea.R", "04" = "04_deconvolution.R")
todo <- if (length(args) > 1) args[-1] else names(steps)
bad <- setdiff(todo, names(steps))
if (length(bad)) stop("Unknown step(s): ", paste(bad, collapse = ", "), ". Choose from ", paste(names(steps), collapse = ", "))

for (st in todo) {
  cat("\n================ Step", st, "================\n")
  # Each step runs in a fresh R process, so steps can't leak objects into each other.
  status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(file.path(here, "R", steps[[st]])), shQuote(normalizePath(args[1]))))
  if (status != 0) stop("Step ", st, " failed (exit status ", status, "). See the messages above.")
}
cat("\nAll requested steps finished.\n")
