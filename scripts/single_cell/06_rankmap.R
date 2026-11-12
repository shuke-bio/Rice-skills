#!/usr/bin/env Rscript
###############################################################################
# 06_rankmap.R -- RankMap reference-based cell type annotation
#
# 论文：Cheng J. et al. BMC Bioinformatics 2026. doi:10.1186/s12859-026-06699-3
# 代码：https://github.com/jinming-cheng/RankMap （GPL-3.0；Bioconductor）
#
# 说明：RankMap 用 top-k 秩特征 + 弹性网多项回归；本脚本只做运行时调用，
#       未安装时生成可执行计划。
#
# 用法：
#   Rscript scripts/single_cell/06_rankmap.R --reference ref.rds --query query.rds \
#       --ref-labels cell_type --outdir results/single_cell/06_rankmap --run
#   Rscript scripts/single_cell/06_rankmap.R --demo --outdir results/single_cell/06_rankmap_demo
###############################################################################
args <- commandArgs(trailingOnly = TRUE)
opt <- function(key, default = NULL) {
  i <- match(paste0("--", key), args)
  if (is.na(i)) return(default)
  if (i == length(args) || startsWith(args[i + 1], "--")) return(TRUE)
  args[i + 1]
}
outdir <- opt("outdir", "results/single_cell/06_rankmap")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
run <- isTRUE(opt("run", FALSE))
ref <- opt("reference", "ref.rds"); query <- opt("query", "query.rds")
lab <- opt("ref-labels", "cell_type"); k <- opt("k", "100")
plan <- c(
  "library(RankMap)",
  sprintf("ref <- readRDS('%s')", ref),
  sprintf("query <- readRDS('%s')", query),
  sprintf("pred <- RankMap::RankMap(ref_data=ref, ref_labels=ref$%s, new_data=query, k=%s)", lab, k),
  sprintf("write.csv(pred, '%s/rankmap_predictions.csv', row.names=FALSE)", outdir)
)
writeLines(plan, file.path(outdir, "rankmap_plan.R"))
if (run && requireNamespace("RankMap", quietly = TRUE)) {
  source(file.path(outdir, "rankmap_plan.R"), local = TRUE)
  cat("[rankmap] finished ->", outdir, "\n")
} else {
  cat("[rankmap] plan written (install RankMap from Bioconductor; use --run to execute)\n")
  cat("[rankmap] ->", file.path(outdir, "rankmap_plan.R"), "\n")
}
writeLines(c(paste0("date=", format(Sys.time(), "%Y-%m-%dT%H:%M:%S")),
             paste0("RankMap=", requireNamespace("RankMap", quietly = TRUE)),
             paste0("run=", run)), file.path(outdir, "run_info.txt"))
