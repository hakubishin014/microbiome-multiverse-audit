#!/usr/bin/env bash
# Bootstrap micromamba and two isolated osx-64 (Rosetta 2) QIIME 2 environments
# (2026.10 latest + 2024.5 legacy) physically stored on the external APFS drive
# via a space-free symlink ($HOME/.bioinfo_mamba) to prevent POSIX shebang breakage.

set -euo pipefail

PROJECT_ROOT="${BIOINFO_PROJECT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
EXTERNAL_MAMBA_DIR="${PROJECT_ROOT}/.micromamba"
MAMBA_SYMLINK="${HOME}/.bioinfo_mamba"
ENVS_DIR="${PROJECT_ROOT}/envs"
LOG_FILE="${PROJECT_ROOT}/results/resource_logs/qiime2_env_versions.txt"

URL_Q2_2026="https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2026.10/qiime2/released/rachis-qiime2-osx-64-conda.yml"
URL_Q2_2024="https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.5-py39-osx-conda.yml"

mkdir -p "${EXTERNAL_MAMBA_DIR}" "${ENVS_DIR}" "${PROJECT_ROOT}/results/resource_logs"

# 1. Verify Rosetta 2 support on Apple Silicon
if ! /usr/bin/arch -x86_64 /usr/bin/true 2>/dev/null; then
  echo "ERROR: Rosetta 2 is required for osx-64 QIIME 2 environments. Run: softwareupdate --install-rosetta" >&2
  exit 1
fi

# 2. Link space-free prefix to external APFS volume (keeps internal SSD untouched)
if [ -L "${MAMBA_SYMLINK}" ]; then
  rm -f "${MAMBA_SYMLINK}"
elif [ -e "${MAMBA_SYMLINK}" ]; then
  echo "ERROR: ${MAMBA_SYMLINK} already exists and is not a symlink." >&2
  exit 1
fi
ln -s "${EXTERNAL_MAMBA_DIR}" "${MAMBA_SYMLINK}"
export MAMBA_ROOT_PREFIX="${MAMBA_SYMLINK}"
export CONDA_SUBDIR="osx-64"

echo "[setup] MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX} -> ${EXTERNAL_MAMBA_DIR}"

# 3. Install micromamba via Homebrew if absent
if ! command -v micromamba >/dev/null 2>&1; then
  echo "[setup] Installing micromamba via Homebrew..."
  brew install micromamba
fi

# 4. Download & snapshot official locked QIIME 2 osx-64 environment YAML files
echo "[setup] Downloading official QIIME 2 2026.10 and 2024.5 osx-64 specs..."
curl -fsSL "${URL_Q2_2026}" -o "${ENVS_DIR}/qiime2-2026.10-osx64.yml"
curl -fsSL "${URL_Q2_2024}" -o "${ENVS_DIR}/qiime2-2024.5-osx64.yml"

# 5. Create QIIME 2 2026.10 (osx-64)
if [ ! -d "${MAMBA_ROOT_PREFIX}/envs/qiime2-2026.10" ]; then
  echo "[setup] Creating qiime2-2026.10 (osx-64) on external APFS drive..."
  CONDA_SUBDIR=osx-64 micromamba create -y \
    --platform osx-64 \
    -n qiime2-2026.10 \
    -f "${ENVS_DIR}/qiime2-2026.10-osx64.yml"
else
  echo "[setup] Environment qiime2-2026.10 already exists; skipping create."
fi

# 6. Create QIIME 2 2024.5 (osx-64)
if [ ! -d "${MAMBA_ROOT_PREFIX}/envs/qiime2-2024.5" ]; then
  echo "[setup] Creating qiime2-2024.5 (osx-64) on external APFS drive..."
  CONDA_SUBDIR=osx-64 micromamba create -y \
    --platform osx-64 \
    -n qiime2-2024.5 \
    -f "${ENVS_DIR}/qiime2-2024.5-osx64.yml"
else
  echo "[setup] Environment qiime2-2024.5 already exists; skipping create."
fi

# 7. Clean package download cache and rewrite resolved space-containing prefixes
#    in text scripts/wrappers back to the space-free symlink ($HOME/.bioinfo_mamba)
micromamba clean -a -y || true

python3 - "${EXTERNAL_MAMBA_DIR}" "${MAMBA_SYMLINK}" <<'PY'
import sys
from pathlib import Path

old_b = sys.argv[1].encode("utf-8")
new_b = sys.argv[2].encode("utf-8")
root = Path(sys.argv[1]) / "envs"
subdirs = ["bin", "sbin", "etc", "libexec", "lib/R/bin", "lib/R/etc", "lib/pkgconfig", "share/pkgconfig"]

for env in ["qiime2-2026.10", "qiime2-2024.5"]:
    p = root / env
    patched = 0
    for sub in subdirs:
        d = p / sub
        if not d.exists():
            continue
        for f in d.rglob("*"):
            if f.is_file() and not f.is_symlink():
                try:
                    if f.stat().st_size > 5 * 1024 * 1024:
                        continue
                    raw = f.read_bytes()
                    if b"\x00" in raw:
                        continue
                    if old_b in raw:
                        mode = f.stat().st_mode
                        f.write_bytes(raw.replace(old_b, new_b))
                        f.chmod(mode)
                        patched += 1
                except Exception:
                    pass
    print(f"[setup] Rewrote space-containing prefix in {patched} text files for {env}")
PY

# 7b. Ensure Bioconductor GenomeInfoDbData post-link package is installed in qiime2-2024.5
if [ ! -d "${MAMBA_SYMLINK}/envs/qiime2-2024.5/lib/R/library/GenomeInfoDbData" ] && \
   [ -x "${MAMBA_SYMLINK}/envs/qiime2-2024.5/bin/.bioconductor-genomeinfodbdata-post-link.sh" ]; then
  echo "[setup] Running Bioconductor GenomeInfoDbData post-link installer with space-free PREFIX..."
  PREFIX="${MAMBA_SYMLINK}/envs/qiime2-2024.5" micromamba run -n qiime2-2024.5 \
    "${MAMBA_SYMLINK}/envs/qiime2-2024.5/bin/.bioconductor-genomeinfodbdata-post-link.sh"
fi

{
  echo "=== QIIME 2 Environment Verification ($(date -u +%Y-%m-%dT%H:%M:%SZ)) ==="
  echo "MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX} -> $(readlink "${MAMBA_SYMLINK}")"
  echo ""
  echo "--- qiime2-2026.10 ---"
  micromamba run -n qiime2-2026.10 qiime info
  micromamba run -n qiime2-2026.10 python -c "import sklearn; print('scikit-learn:', sklearn.__version__)"
  micromamba run -n qiime2-2026.10 Rscript -e 'library(dada2); cat("dada2:", as.character(packageVersion("dada2")), "\n")'
  micromamba run -n qiime2-2026.10 vsearch --version 2>&1 | sed -n 1p
  echo ""
  echo "--- qiime2-2024.5 ---"
  micromamba run -n qiime2-2024.5 qiime info
  micromamba run -n qiime2-2024.5 python -c "import sklearn; print('scikit-learn:', sklearn.__version__)"
  micromamba run -n qiime2-2024.5 Rscript -e 'library(dada2); cat("dada2:", as.character(packageVersion("dada2")), "\n")'
  micromamba run -n qiime2-2024.5 vsearch --version 2>&1 | sed -n 1p
} | tee "${LOG_FILE}"

echo "[setup] Completed! Version log written to ${LOG_FILE}"
