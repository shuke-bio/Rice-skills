#!/usr/bin/env Rscript
###############################################################################
# 14_panvar.R -- panvaR GWAS peak fine-mapping wrapper
#
# 出处：Luebbert C. et al. bioRxiv 2026. doi:10.64898/2026.07.15.738769
#       （预印本，尚未同行评审）
# 代码：https://github.com/danforthcenter/panvaR （GPL-3.0）
# 依赖：PLINK2、BCFtools、VCFtools、tabix、SnpSift/JRE
#
# 用法：
#   Rscript scripts/qtl/14_panvar.R --vcf geno.vcf.gz --phenotype phe.tsv \
#       --tag-snps Chr04:66529675 --outdir results/qtl/14_panvar --run
#   Rscript scripts/qtl/14_panvar.R --demo --outdir results/qtl/14_panvar_demo
###############################################################################
args <- commandArgs(trailingOnly = TRUE)
opt <- function(key, default = NULL) {
  i <- match(paste0("--", key), args)
  if (is.na(i)) return(default)
  if (i == length(args) || startsWith(args[i + 1], "--")) return(TRUE)
  args[i + 1]
}
outdir <- opt("outdir", "results/qtl/14_panvar")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
run <- isTRUE(opt("run", FALSE))
vcf <- opt("vcf", "geno.vcf.gz"); phe <- opt("phenotype", "phe.tsv")
tag <- opt("tag-snps", "Chr01:1000000")
plan <- c(
  "library(panvaR)",
  sprintf("res <- panvaR::panvar_func(vcf_file_path='%s', phenotype_data='%s', tag_snps='%s')", vcf, phe, tag),
  sprintf("saveRDS(res, '%s/panvar_result.rds')", outdir),
  "# 交互图/候选基因表按 panvaR 返回对象导出"
)
writeLines(plan, file.path(outdir, "panvar_plan.R"))
if (run && requireNamespace("panvaR", quietly = TRUE)) {
  source(file.path(outdir, "panvar_plan.R"), local = TRUE)
  cat("[panvar] finished ->", outdir, "\n")
} else {
  cat("[panvar] plan written (preprint; install from GitHub; use --run to execute)\n")
  cat("[panvar] ->", file.path(outdir, "panvar_plan.R"), "\n")
}
writeLines(c(paste0("date=", format(Sys.time(), "%Y-%m-%dT%H:%M:%S")),
             paste0("panvaR=", requireNamespace("panvaR", quietly = TRUE)),
             paste0("run=", run)), file.path(outdir, "run_info.txt"))
