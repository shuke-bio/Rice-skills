#!/usr/bin/env bash
# Rice-skills bootstrap: install a private Miniforge runtime (Python + R) and
# create the rice-skills conda environment. No administrator rights required.
#
# Usage:
#   bash install/bootstrap.sh --check
#   bash install/bootstrap.sh            # asks for confirmation
#   bash install/bootstrap.sh --yes      # unattended
#   bash install/bootstrap.sh --prefix "$HOME/.rice-runtime"
#
# The script does NOT run during analysis and does NOT silently modify PATH.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PREFIX="${RICE_RUNTIME_PREFIX:-$HOME/.rice-skills-runtime}"
ENV_NAME="${RICE_ENV_NAME:-rice-skills}"
ASSUME_YES=0
CHECK_ONLY=0
USE_SYSTEM=0
INSTALLER_URL=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --check) CHECK_ONLY=1; shift;;
    --yes|-y) ASSUME_YES=1; shift;;
    --use-system) USE_SYSTEM=1; shift;;
    --prefix) PREFIX="$2"; shift 2;;
    --env-name) ENV_NAME="$2"; shift 2;;
    --url) INSTALLER_URL="$2"; shift 2;;
    -h|--help) sed -n '1,26p' "$0"; exit 0;;
    *) echo "Unknown argument: $1" >&2; exit 2;;
  esac
done

find_conda() {
  if command -v conda >/dev/null 2>&1; then command -v conda; return 0; fi
  if [[ -x "$PREFIX/bin/conda" ]]; then echo "$PREFIX/bin/conda"; return 0; fi
  if [[ -x "$PREFIX/Scripts/conda.exe" ]]; then echo "$PREFIX/Scripts/conda.exe"; return 0; fi
  return 1
}

CONDA="$(find_conda || true)"
echo "Rice-skills bootstrap"
echo "  repo:   $ROOT"
echo "  prefix: $PREFIX"
echo "  env:    $ENV_NAME"
echo "  conda:  ${CONDA:-not found}"

if [[ $CHECK_ONLY -eq 1 ]]; then
  echo "  Rscript: $(command -v Rscript || echo 'not found')"
  echo "  python:  $(command -v python3 || command -v python || echo 'not found')"
  echo "Check only; nothing installed."
  exit 0
fi

if [[ $USE_SYSTEM -eq 1 ]]; then
  RSCRIPT="$(command -v Rscript || true)"
  if [[ -z "$RSCRIPT" ]]; then
    for cand in /c/Program\ Files/R/R-*/bin/Rscript.exe; do
      [[ -x "$cand" ]] && RSCRIPT="$cand" && break
    done
  fi
  PYTHON="$(command -v python3 || command -v python || true)"
  if [[ -z "$RSCRIPT" || -z "$PYTHON" ]]; then
    echo "Use-system requested, but Rscript/Python was not found." >&2
    echo "Install R >= 4.3 and Python >= 3.10, or run without --use-system." >&2
    exit 1
  fi
  echo "Using existing R: $RSCRIPT"
  echo "Using existing Python: $PYTHON"
  if [[ $ASSUME_YES -ne 1 ]]; then
    read -r -p "Install missing Python/R packages into the existing runtime? [y/N] " reply
    case "$reply" in y|Y|yes|YES) ;; *) echo "Cancelled."; exit 0;; esac
  fi
  "$PYTHON" -m venv "$ROOT/.rice-venv"
  "$ROOT/.rice-venv/bin/python" -m pip install --upgrade pip
  "$ROOT/.rice-venv/bin/python" -m pip install -r "$ROOT/requirements.txt"
  "$RSCRIPT" "$ROOT/install/install_r_deps.R" --install
  "$ROOT/.rice-venv/bin/python" -c "import sys; print('Python', sys.version.split()[0])"
  "$RSCRIPT" -e 'cat("R", getRversion(), "\n")'
  mkdir -p "$ROOT/runtime"
  printf '{\n  "mode": "system",\n  "rscript": "%s",\n  "python": "%s",\n  "created": "%s"\n}\n' "$RSCRIPT" "$PYTHON" "$(date -Iseconds 2>/dev/null || date)" > "$ROOT/runtime/bootstrap_report.json"
  echo "Done. Python venv: $ROOT/.rice-venv"
  echo "Run with: $ROOT/.rice-venv/bin/python scripts/..."
  exit 0
fi

if [[ -z "$CONDA" ]]; then
  case "$(uname -s)" in
    Linux*)  PLATFORM="Linux-x86_64"; INSTALLER="Miniforge3-Linux-x86_64.sh";;
    Darwin*) if [[ "$(uname -m)" == "arm64" ]]; then PLATFORM="MacOSX-arm64"; INSTALLER="Miniforge3-MacOSX-arm64.sh"; else PLATFORM="MacOSX-x86_64"; INSTALLER="Miniforge3-MacOSX-x86_64.sh"; fi;;
    *) echo "Unsupported OS: $(uname -s). On Windows use install/bootstrap.ps1." >&2; exit 1;;
  esac
  INSTALLER_URL="${INSTALLER_URL:-https://github.com/conda-forge/miniforge/releases/latest/download/$INSTALLER}"
  echo
  echo "No conda found. This will download Miniforge (~100 MB) and install it"
  echo "under $PREFIX, then create the '$ENV_NAME' environment (~8 GB, 20-60 min)."
  echo "Installer: $INSTALLER_URL"
  if [[ $ASSUME_YES -ne 1 ]]; then
    read -r -p "Continue? [y/N] " reply
    case "$reply" in y|Y|yes|YES) ;; *) echo "Cancelled."; exit 0;; esac
  fi
  mkdir -p "$(dirname "$PREFIX")"
  tmp="$(mktemp -d)"
  trap 'rm -rf "$tmp"' EXIT
  if command -v curl >/dev/null 2>&1; then
    curl -fL --retry 3 --connect-timeout 20 -o "$tmp/miniforge.sh" "$INSTALLER_URL"
  elif command -v wget >/dev/null 2>&1; then
    wget -O "$tmp/miniforge.sh" "$INSTALLER_URL"
  else
    echo "Need curl or wget to download Miniforge." >&2; exit 1
  fi
  bash "$tmp/miniforge.sh" -b -p "$PREFIX"
  CONDA="$PREFIX/bin/conda"
fi

if ! "$CONDA" env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
  echo "Creating conda environment '$ENV_NAME' from environment.yml ..."
  "$CONDA" env create -f "$ROOT/environment.yml"
else
  echo "Updating existing conda environment '$ENV_NAME' ..."
  "$CONDA" env update -n "$ENV_NAME" -f "$ROOT/environment.yml" --prune
fi

echo "Verifying runtime ..."
"$CONDA" run -n "$ENV_NAME" python -c "import sys; print('Python', sys.version.split()[0])"
"$CONDA" run -n "$ENV_NAME" Rscript -e 'cat("R", getRversion(), "\n")'

mkdir -p "$ROOT/runtime"
{
  echo "{"
  echo "  \"prefix\": \"$PREFIX\","
  echo "  \"env\": \"$ENV_NAME\","
  echo "  \"conda\": \"$CONDA\","
  echo "  \"created\": \"$(date -Iseconds 2>/dev/null || date)\""
  echo "}"
} > "$ROOT/runtime/bootstrap_report.json"

echo
echo "Done. Activate with:"
echo "  source \"$PREFIX/etc/profile.d/conda.sh\" && conda activate $ENV_NAME"
echo "Or run scripts with:"
echo "  \"$CONDA\" run -n $ENV_NAME python scripts/..."
echo "Report: $ROOT/runtime/bootstrap_report.json"
