#!/usr/bin/env bash
###############################################################################
# 12_gratools.sh -- GraTools pangenome graph stats / core-dispensable / group-specific
#
# 论文：Ravel S. et al. BMC Bioinformatics 2026. doi:10.1186/s12859-026-06657-z
# 文档：https://gratools.readthedocs.io （GPLv3；运行时调用，不并入本仓库）
#
# 用法：
#   bash scripts/pangenome/12_gratools.sh --gfa rice.gfa --groups-a indica.txt \
#       --groups-b japonica.txt --outdir results/pangenome/12_gratools
#   bash scripts/pangenome/12_gratools.sh --demo --outdir results/pangenome/12_gratools_demo
###############################################################################
set -euo pipefail
GFA=""; A=""; B=""; OUT="results/pangenome/12_gratools"; SHARED=90; SPEC=10; LEN=50; RUN=0; DEMO=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --gfa) GFA="$2"; shift 2;;
    --groups-a) A="$2"; shift 2;;
    --groups-b) B="$2"; shift 2;;
    --outdir) OUT="$2"; shift 2;;
    --shared-min) SHARED="$2"; shift 2;;
    --specific-max) SPEC="$2"; shift 2;;
    --filter-len) LEN="$2"; shift 2;;
    --run) RUN=1; shift;;
    --demo) DEMO=1; shift;;
    -h|--help) sed -n '1,40p' "$0"; exit 0;;
    *) echo "Unknown arg: $1" >&2; exit 1;;
  esac
done
mkdir -p "$OUT"
if [[ $DEMO -eq 1 ]]; then
  GFA="$OUT/demo.gfa"; A="$OUT/groupA.txt"; B="$OUT/groupB.txt"
  printf 'H\tVN:Z:1.0\nS\t1\tACGT\nP\tref\t1\t*\n' > "$GFA"
  printf 'S1\nS2\n' > "$A"; printf 'S3\nS4\n' > "$B"
  echo "[gratools] demo inputs -> $OUT"
fi
[[ -n "$GFA" && -f "$GFA" ]] || { echo "Need --gfa or --demo" >&2; exit 1; }
PLAN="$OUT/tool_plan.txt"
{
  echo "# GraTools plan ($(date -Iseconds))"
  echo "gratools stats --gfa $GFA > $OUT/stats.txt"
  echo "gratools pan_ratio --gfa $GFA --input-as-percentage --shared-min $SHARED --specific-percent-max $SPEC --filter-len $LEN > $OUT/pan_ratio.txt"
  if [[ -n "$A" && -n "$B" ]]; then
    echo "gratools specific_groups_sample --gfa $GFA --samples-list-A $A --samples-list-B $B > $OUT/group_specific.txt"
  fi
} > "$PLAN"
cat "$PLAN"
if [[ $RUN -eq 1 ]]; then
  command -v gratools >/dev/null 2>&1 || { echo "[gratools] not found; pip install gratools" >&2; exit 1; }
  gratools stats --gfa "$GFA" > "$OUT/stats.txt"
  gratools pan_ratio --gfa "$GFA" --input-as-percentage --shared-min "$SHARED" \
    --specific-percent-max "$SPEC" --filter-len "$LEN" > "$OUT/pan_ratio.txt"
  if [[ -n "$A" && -n "$B" ]]; then
    gratools specific_groups_sample --gfa "$GFA" --samples-list-A "$A" \
      --samples-list-B "$B" > "$OUT/group_specific.txt"
  fi
  echo "[gratools] finished -> $OUT"
fi
