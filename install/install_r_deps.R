#!/usr/bin/env Rscript
# Install the core Rice-skills R packages into an existing R installation.
# Usage:
#   Rscript install/install_r_deps.R --check
#   Rscript install/install_r_deps.R --install
# This is for the --use-system bootstrap path; the conda environment is preferred.

args <- commandArgs(trailingOnly = TRUE)
check_only <- "--check" %in% args
do_install <- "--install" %in% args

if (getRversion() < "4.3.0") {
  stop("R >= 4.3 is required; found ", getRversion())
}

cran <- c(
  "jsonlite", "ggplot2", "ggrepel", "pheatmap", "igraph", "ggraph",
  "dplyr", "readr", "tidyr", "stringr", "tibble", "UpSetR", "ggalluvial",
  "circlize", "patchwork", "pROC", "randomForest", "ragg"
)
bioc <- c(
  "DESeq2", "edgeR", "limma", "clusterProfiler", "org.Osativa.eg.db",
  "ReactomePA", "fgsea", "WGCNA", "MOFA2", "mixOmics", "ComplexHeatmap",
  "imputeLCMD", "preprocessCore", "sva", "methylKit", "ChIPseeker",
  "rtracklayer", "apeglm", "GSEABase", "DOSE", "enrichplot", "STRINGdb",
  "HDF5Array"
)
all_pkgs <- c(cran, bioc)
missing <- all_pkgs[!vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)]

cat("R:", as.character(getRversion()), "\n")
cat("Missing:", if (length(missing)) paste(missing, collapse = ", ") else "none", "\n")
if (check_only || length(missing) == 0) quit(status = 0)
if (!do_install) {
  cat("Nothing installed. Re-run with --install after confirming.\n")
  quit(status = 0)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
options(Ncpus = max(1L, parallel::detectCores() - 1L))
BiocManager::install(missing, ask = FALSE, update = FALSE)
