#!/usr/bin/env bash
# Build isolated secondary statistical analysis environment (daa-stats) on the
# external APFS drive without mutating locked QIIME 2 environments.

set -euo pipefail

PROJECT_ROOT="${BIOINFO_PROJECT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
EXTERNAL_MAMBA_DIR="${PROJECT_ROOT}/.micromamba"
MAMBA_SYMLINK="${HOME}/.bioinfo_mamba"
SPEC_YML="${PROJECT_ROOT}/envs/daa-stats.yml"
LOG_FILE="${PROJECT_ROOT}/results/resource_logs/daa_env_versions.txt"

export MAMBA_ROOT_PREFIX="${MAMBA_SYMLINK}"

if [ ! -d "${MAMBA_ROOT_PREFIX}/envs/daa-stats" ]; then
  echo "[daa-env] Creating daa-stats (attempting native osx-arm64 first)..."
  if ! micromamba create -y --platform osx-arm64 -n daa-stats -f "${SPEC_YML}"; then
    echo "[daa-env] Falling back to osx-64 (Rosetta 2) for Bioconductor compatibility..."
    rm -rf "${MAMBA_ROOT_PREFIX}/envs/daa-stats"
    CONDA_SUBDIR=osx-64 micromamba create -y --platform osx-64 -n daa-stats -f "${SPEC_YML}"
  fi
else
  echo "[daa-env] Environment daa-stats already exists; skipping create."
fi

micromamba clean -a -y || true

# Rewrite space-containing prefix in text scripts/R configs to space-free symlink
python3 - "${EXTERNAL_MAMBA_DIR}" "${MAMBA_SYMLINK}" <<'PY'
import sys
from pathlib import Path

old_b = sys.argv[1].encode("utf-8")
new_b = sys.argv[2].encode("utf-8")
p = Path(sys.argv[1]) / "envs" / "daa-stats"
subdirs = ["bin", "sbin", "etc", "libexec", "lib/R/bin", "lib/R/etc", "lib/pkgconfig", "share/pkgconfig"]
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
print(f"[daa-env] Rewrote space-containing prefix in {patched} text files for daa-stats")
PY

# Run Bioconductor GenomeInfoDbData post-link installer with space-free PREFIX
if [ ! -d "${MAMBA_SYMLINK}/envs/daa-stats/lib/R/library/GenomeInfoDbData" ] && \
   [ -x "${MAMBA_SYMLINK}/envs/daa-stats/bin/.bioconductor-genomeinfodbdata-post-link.sh" ]; then
  echo "[daa-env] Installing Bioconductor GenomeInfoDbData via post-link script..."
  PREFIX="${MAMBA_SYMLINK}/envs/daa-stats" micromamba run -n daa-stats \
    "${MAMBA_SYMLINK}/envs/daa-stats/bin/.bioconductor-genomeinfodbdata-post-link.sh"
fi

# Rebuild r-directlabels natively if conda-forge shipped a non-arm64 ELF binary
if [ -f "${MAMBA_SYMLINK}/envs/daa-stats/lib/R/library/directlabels/libs/directlabels.so" ] && \
   file "${MAMBA_SYMLINK}/envs/daa-stats/lib/R/library/directlabels/libs/directlabels.so" | grep -q "ELF"; then
  echo "[daa-env] Rebuilding directlabels natively for arm64 from CRAN..."
  micromamba run -n daa-stats Rscript -e 'install.packages("directlabels", repos="https://cloud.r-project.org", quiet=TRUE)'
fi

# Note: scripts/06b_daa_methods.R includes exact Zhou et al. (2022) LinDA implementation
# so optional CRAN MicrobiomeStat install is not required.

{
  echo "=== daa-stats Environment Verification ($(date -u +%Y-%m-%dT%H:%M:%SZ)) ==="
  micromamba run -n daa-stats Rscript -e '
pkgs <- c("ALDEx2", "ANCOMBC", "DESeq2", "vegan", "lme4", "MicrobiomeStat")
for (p in pkgs) {
  v <- if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT_INSTALLED"
  cat(sprintf("R %-16s %s\n", p, v))
}
'
  micromamba run -n daa-stats python -c '
import numpy, pandas, scipy, statsmodels, matplotlib, seaborn
print("Python numpy:", numpy.__version__, "pandas:", pandas.__version__, "scipy:", scipy.__version__, "statsmodels:", statsmodels.__version__, "matplotlib:", matplotlib.__version__, "seaborn:", seaborn.__version__)
'
} | tee "${LOG_FILE}"
