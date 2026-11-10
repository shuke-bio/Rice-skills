#!/usr/bin/env bash
###############################################################################
# 15_kmeria.sh -- official KMERIA k-mer GWAS wrapper (plan-first)
#
# 论文：Chen S. et al. Nat Genet 2026;58:1711-1721. doi:10.1038/s41588-026-02641-8
# 代码：https://github.com/Sh1ne111/KMERIA （C/C++，Linux；许可使用前核验）
#
# 说明：官方流程为 count -> kctm -> filter -> m2b -> asso；
#       本脚本调用官方 kmeria_wrapper.pl，不重写算法。Windows 仅生成计划。
#
# 用法：
#   bash scripts/gwas/15_kmeria.sh --fastq-dir fastq --samples samples.txt \
#       --pheno pheno.txt --depth-file depth.tsv --outdir results/gwas/15_kmeria --ploidy 2
#   bash scripts/gwas/15_kmeria.sh --demo --outdir results/gwas/15_kmeria_demo
###############################################################################
set -euo pipefail
FASTQ=""; SAMPLES=""; PHENO=""; DEPTH=""; OUT="results/gwas/15_kmeria"
KMER=31; PLOIDY=2; THREADS=16; MEM=32; RUN=0; DEMO=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --fastq-dir) FASTQ="$2"; shift 2;;
    --samples) SAMPLES="$2"; shift 2;;
    --pheno) PHENO="$2"; shift 2;;
    --depth-file) DEPTH="$2"; shift 2;;
    --outdir) OUT="$2"; shift 2;;
    --kmer) KMER="$2"; shift 2;;
    --ploidy) PLOIDY="$2"; shift 2;;
    --threads) THREADS="$2"; shift 2;;
    --memory) MEM="$2"; shift 2;;
    --run) RUN=1; shift;;
    --demo) DEMO=1; shift;;
    -h|--help) sed -n '1,40p' "$0"; exit 0;;
    *) echo "Unknown arg: $1" >&2; exit 1;;
  esac
done
mkdir -p "$OUT"
if [[ $DEMO -eq 1 ]]; then
  FASTQ="$OUT/demo_fastq"; mkdir -p "$FASTQ"; : > "$FASTQ/demo.fq.gz"
  SAMPLES="$OUT/demo_samples.txt"; printf 'S1\nS2\n' > "$SAMPLES"
  PHENO="$OUT/demo_pheno.txt"; printf '1.2\n0.8\n' > "$PHENO"
  DEPTH="$OUT/demo_depth.tsv"; printf 'S1\t30\nS2\t28\n' > "$DEPTH"
  echo "[kmeria] demo inputs -> $OUT"
fi
[[ -n "$FASTQ" && -n "$SAMPLES" && -n "$PHENO" ]] || { echo "Need --fastq-dir --samples --pheno, or --demo" >&2; exit 1; }
[[ -n "$DEPTH" ]] || DEPTH="$OUT/depth.tsv"
PLAN="$OUT/tool_plan.txt"
{
  echo "# KMERIA official wrapper plan ($(date -Iseconds))"
  echo "perl kmeria_wrapper.pl --step all \\"
  echo "  --input $FASTQ --output $OUT \\"
  echo "  --samples $SAMPLES --pheno $PHENO --depth-file $DEPTH \\"
  echo "  --kmer $KMER --ploidy $PLOIDY --threads $THREADS --memory $MEM"
  echo "# steps: count -> kctm -> filter -> m2b -> asso"
  echo "# post-GWAS: map significant k-mers to linear genome or graph pangenome"
  echo "# note: Linux/C++ only; license must be verified before redistribution"
} > "$PLAN"
cat "$PLAN"
if [[ $RUN -eq 1 ]]; then
  command -v perl >/dev/null 2>&1 || { echo "[kmeria] perl not found" >&2; exit 1; }
  command -v kmeria_wrapper.pl >/dev/null 2>&1 || { echo "[kmeria] kmeria_wrapper.pl not in PATH; see https://github.com/Sh1ne111/KMERIA" >&2; exit 1; }
  kmeria_wrapper.pl --step all --input "$FASTQ" --output "$OUT" \
    --samples "$SAMPLES" --pheno "$PHENO" --depth-file "$DEPTH" \
    --kmer "$KMER" --ploidy "$PLOIDY" --threads "$THREADS" --memory "$MEM" \
    > "$OUT/kmeria.log" 2>&1
  echo "[kmeria] finished -> $OUT"
fi
