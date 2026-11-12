#!/usr/bin/env bash
###############################################################################
# 16_genobridge.sh -- GenoBridge prediction-gated GWAS wrapper (plan-first)
#
# 论文：Singh N.P. & Mendu V. Plant Methods 2026. doi:10.1186/s13007-026-01596-5
# 代码：https://github.com/nps-genomics/GenoBridge （Apache-2.0；Linux x86_64）
#
# 流程：genobridge-predict（多模型 CV + 预测力）-> genobridge-gwas（仅过 gate 的性状）
#
# 用法：
#   bash scripts/gwas/16_genobridge.sh --vcf geno.vcf --phenotype phe.csv \
#       --gff genes.gff3 --outdir results/gwas/16_genobridge --gate 0.30
#   bash scripts/gwas/16_genobridge.sh --demo --outdir results/gwas/16_genobridge_demo
###############################################################################
set -euo pipefail
VCF=""; PHENO=""; GFF=""; OUT="results/gwas/16_genobridge"; GATE=0.30; ACC="accession_id"; RUN=0; DEMO=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --vcf) VCF="$2"; shift 2;;
    --phenotype) PHENO="$2"; shift 2;;
    --gff) GFF="$2"; shift 2;;
    --outdir) OUT="$2"; shift 2;;
    --gate) GATE="$2"; shift 2;;
    --accession-col) ACC="$2"; shift 2;;
    --run) RUN=1; shift;;
    --demo) DEMO=1; shift;;
    -h|--help) sed -n '1,40p' "$0"; exit 0;;
    *) echo "Unknown arg: $1" >&2; exit 1;;
  esac
done
mkdir -p "$OUT"
if [[ $DEMO -eq 1 ]]; then
  VCF="$OUT/demo.vcf"; PHENO="$OUT/demo_pheno.csv"; GFF="$OUT/demo.gff3"
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' > "$VCF"
  printf 'accession_id,Trait1\nS1,1.0\nS2,0.8\n' > "$PHENO"
  printf '##gff-version 3\nchr1\ttest\tgene\t1\t100\t.\t+\t.\tID=G1\n' > "$GFF"
  echo "[genobridge] demo inputs -> $OUT"
fi
[[ -n "$VCF" && -n "$PHENO" && -n "$GFF" ]] || { echo "Need --vcf --phenotype --gff, or --demo" >&2; exit 1; }
PLAN="$OUT/tool_plan.txt"
{
  echo "# GenoBridge plan ($(date -Iseconds))"
  echo "genobridge-predict --phenotype $PHENO --vcf $VCF --accession-col $ACC --output $OUT/predict --no-outlier-removal"
  echo "genobridge-gwas --phenotype $PHENO --vcf $VCF --gff $GFF --accession-col $ACC \\"
  echo "  --ml-results $OUT/predict/phenotype_prediction_results.csv --gate $GATE --output $OUT/gwas"
  echo "# step 1: model selection + CV prediction; step 2: only traits passing --gate enter GWAS"
  echo "# note: Linux x86_64 only; Apache-2.0; compiled modules are not bundled"
} > "$PLAN"
cat "$PLAN"
if [[ $RUN -eq 1 ]]; then
  command -v genobridge-predict >/dev/null 2>&1 || { echo "[genobridge] not in PATH; install via conda channel nps-genomics" >&2; exit 1; }
  genobridge-predict --phenotype "$PHENO" --vcf "$VCF" --accession-col "$ACC" \
    --output "$OUT/predict" --no-outlier-removal > "$OUT/predict.log" 2>&1
  genobridge-gwas --phenotype "$PHENO" --vcf "$VCF" --gff "$GFF" --accession-col "$ACC" \
    --ml-results "$OUT/predict/phenotype_prediction_results.csv" --gate "$GATE" \
    --output "$OUT/gwas" > "$OUT/gwas.log" 2>&1
  echo "[genobridge] finished -> $OUT/gwas"
fi
