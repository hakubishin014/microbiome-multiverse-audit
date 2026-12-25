#!/usr/bin/env bash
# Download raw V4 (515F-806R) reference databases and build exact scikit-learn-matched
# Naive Bayes classifiers in refs/ for both qiime2-2026.10 (sklearn 1.7.1) and
# qiime2-2024.5 (sklearn 1.4.2), sized for M4 Mac 14 GB RAM execution.
#
# Usage:
#   bash envs/fetch_v4_classifiers.sh              # Download raw & pre-trained files only
#   bash envs/fetch_v4_classifiers.sh --build-all  # Download + fit all V4 NB classifiers

set -euo pipefail

PROJECT_ROOT="${BIOINFO_PROJECT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
REFS_DIR="${PROJECT_ROOT}/refs"
RAW_DIR="${REFS_DIR}/raw_db"
MAMBA_SYMLINK="${HOME}/.bioinfo_mamba"
export MAMBA_ROOT_PREFIX="${MAMBA_SYMLINK}"

mkdir -p "${RAW_DIR}"

# Verified official URLs (200 OK)
GG2_2024_09_V4_NB_URL="https://data.qiime2.org/classifiers/sklearn-1.4.2/greengenes2/2024.09.backbone.v4.nb.sklearn-1.4.2.qza"
GG2_2024_09_V4_NB_SHA="6cafb03bd106100837ebbc611f70caf070109786b15996102edba12b14ea766e"
GG2_2024_09_V4_SEQS_URL="https://ftp.microbio.me/greengenes_release/2024.09/2024.09.backbone.v4.fna.qza"
GG2_2024_09_TAX_URL="https://ftp.microbio.me/greengenes_release/2024.09/2024.09.backbone.tax.qza"

SILVA_138_SEQS_URL="https://data.qiime2.org/2024.5/common/silva-138-99-seqs-515-806.qza"
SILVA_138_TAX_URL="https://data.qiime2.org/2024.5/common/silva-138-99-tax-515-806.qza"

GG_13_8_V4_NB_URL="https://data.qiime2.org/classifiers/sklearn-1.4.2/greengenes/gg-13-8-99-515-806-nb-classifier.qza"
GG_13_8_TAR_URL="https://ftp.microbio.me/greengenes_release/gg_13_5/gg_13_8_otus.tar.gz"

download_if_missing() {
  local url="$1"
  local dest="$2"
  if [ -s "${dest}" ]; then
    echo "[refs] Cached: $(basename "${dest}")"
  else
    echo "[refs] Downloading $(basename "${dest}")..."
    curl -fsSL -C - --retry 3 "${url}" -o "${dest}"
  fi
}

echo "[refs] Step 1/2: Downloading verified pre-trained (sklearn 1.4.2) & V4 reference artifacts..."
download_if_missing "${GG2_2024_09_V4_NB_URL}" "${REFS_DIR}/gg2-2024.09-515-806-nb-q2024.qza"
echo "${GG2_2024_09_V4_NB_SHA}  ${REFS_DIR}/gg2-2024.09-515-806-nb-q2024.qza" | shasum -a 256 -c -

download_if_missing "${GG_13_8_V4_NB_URL}" "${REFS_DIR}/gg-13-8-515-806-nb-q2024.qza"
download_if_missing "${GG2_2024_09_V4_SEQS_URL}" "${RAW_DIR}/gg2-2024.09-backbone-v4-seqs.qza"
download_if_missing "${GG2_2024_09_TAX_URL}" "${RAW_DIR}/gg2-2024.09-backbone-tax.qza"
download_if_missing "${SILVA_138_SEQS_URL}" "${RAW_DIR}/silva-138-99-seqs-515-806.qza"
download_if_missing "${SILVA_138_TAX_URL}" "${RAW_DIR}/silva-138-99-tax-515-806.qza"

if [ "${1:-}" != "--build-all" ]; then
  echo "[refs] Raw V4 references & sklearn-1.4.2 pre-trained classifiers ready."
  echo "[refs] Run with '--build-all' after QIIME 2 environments finish installing."
  exit 0
fi

echo "[refs] Step 2/2: Preparing V4 sequences and fitting exact sklearn-matched NB classifiers..."

# 2A. Greengenes2 2024.09 V4 for qiime2-2026.10 (sklearn 1.7.1)
if [ ! -s "${REFS_DIR}/gg2-2024.09-515-806-nb-q2026.qza" ]; then
  echo "[refs] Fitting Greengenes2 2024.09 V4 NB classifier (qiime2-2026.10)..."
  micromamba run -n qiime2-2026.10 qiime feature-classifier fit-classifier-naive-bayes \
    --i-reference-reads "${RAW_DIR}/gg2-2024.09-backbone-v4-seqs.qza" \
    --i-reference-taxonomy "${RAW_DIR}/gg2-2024.09-backbone-tax.qza" \
    --o-classifier "${REFS_DIR}/gg2-2024.09-515-806-nb-q2026.qza"
fi

# 2B. SILVA 138 (515-806) for qiime2-2026.10 (optional q2024 if --include-q2024-silva)
SILVA_ENV_PAIRS=("qiime2-2026.10:q2026")
if [ "${2:-}" = "--include-q2024-silva" ]; then
  SILVA_ENV_PAIRS+=("qiime2-2024.5:q2024")
fi

for pair in "${SILVA_ENV_PAIRS[@]}"; do
  env_name="${pair%%:*}"
  tag="${pair##*:}"
  out_qza="${REFS_DIR}/silva-138-515-806-nb-${tag}.qza"
  if [ ! -s "${out_qza}" ]; then
    echo "[refs] Fitting SILVA 138 V4 NB classifier (${env_name})..."
    micromamba run -n "${env_name}" qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads "${RAW_DIR}/silva-138-99-seqs-515-806.qza" \
      --i-reference-taxonomy "${RAW_DIR}/silva-138-99-tax-515-806.qza" \
      --o-classifier "${out_qza}"
  fi
done

# 2C. Greengenes 13_8 V4 for qiime2-2026.10 (fast ~10 min fit, legacy DB anchor)
if [ ! -s "${REFS_DIR}/gg-13-8-515-806-nb-q2026.qza" ]; then
  if [ ! -s "${RAW_DIR}/gg-13-8-99-seqs-515-806.qza" ]; then
    if [ ! -s "${RAW_DIR}/gg-13-8-99-seqs.qza" ] || [ ! -s "${RAW_DIR}/gg-13-8-99-tax.qza" ]; then
      download_if_missing "${GG_13_8_TAR_URL}" "${RAW_DIR}/gg_13_8_otus.tar.gz"
      echo "[refs] Extracting 99_otus.fasta and 99_otu_taxonomy.txt from gg_13_8_otus.tar.gz..."
      tar -xzf "${RAW_DIR}/gg_13_8_otus.tar.gz" -C "${RAW_DIR}" \
        gg_13_8_otus/rep_set/99_otus.fasta \
        gg_13_8_otus/taxonomy/99_otu_taxonomy.txt

      micromamba run -n qiime2-2026.10 qiime tools import \
        --type "FeatureData[Sequence]" \
        --input-path "${RAW_DIR}/gg_13_8_otus/rep_set/99_otus.fasta" \
        --output-path "${RAW_DIR}/gg-13-8-99-seqs.qza"

      micromamba run -n qiime2-2026.10 qiime tools import \
        --type "FeatureData[Taxonomy]" \
        --input-format HeaderlessTSVTaxonomyFormat \
        --input-path "${RAW_DIR}/gg_13_8_otus/taxonomy/99_otu_taxonomy.txt" \
        --output-path "${RAW_DIR}/gg-13-8-99-tax.qza"
    fi

    echo "[refs] Extracting V4 (515F-806R) amplicons from Greengenes 13_8..."
    micromamba run -n qiime2-2026.10 qiime feature-classifier extract-reads \
      --i-sequences "${RAW_DIR}/gg-13-8-99-seqs.qza" \
      --p-f-primer "GTGYCAGCMGCCGCGGTAA" \
      --p-r-primer "GGACTACNVGGGTWTCTAAT" \
      --p-min-length 200 \
      --p-max-length 350 \
      --p-n-jobs 2 \
      --o-reads "${RAW_DIR}/gg-13-8-99-seqs-515-806.qza" \
      --o-read-extraction-stats "${RAW_DIR}/gg-13-8-99-extract-stats.qza"

    rm -rf "${RAW_DIR}/gg_13_8_otus" "${RAW_DIR}/gg_13_8_otus.tar.gz" "${RAW_DIR}/gg-13-8-99-seqs.qza"
  fi

  echo "[refs] Fitting Greengenes 13_8 V4 NB classifier (qiime2-2026.10)..."
  micromamba run -n qiime2-2026.10 qiime feature-classifier fit-classifier-naive-bayes \
    --i-reference-reads "${RAW_DIR}/gg-13-8-99-seqs-515-806.qza" \
    --i-reference-taxonomy "${RAW_DIR}/gg-13-8-99-tax.qza" \
    --o-classifier "${REFS_DIR}/gg-13-8-515-806-nb-q2026.qza"
fi

# 2D. SILVA 138.2 (515F-806R) via RESCRIPt inside qiime2-2026.10 (dereplicated V4)
if [ ! -s "${RAW_DIR}/silva-138.2-ssu-nr99-seqs-515-806-derep.qza" ]; then
  echo "[refs] Fetching SILVA 138.2 SSURef_NR99 via RESCRIPt..."
  if [ ! -s "${RAW_DIR}/silva-138.2-ssu-nr99-rna-seqs.qza" ]; then
    micromamba run -n qiime2-2026.10 qiime rescript get-silva-data \
      --p-version "138.2" \
      --p-target "SSURef_NR99" \
      --p-seq-format "unaligned" \
      --o-silva-sequences "${RAW_DIR}/silva-138.2-ssu-nr99-rna-seqs.qza" \
      --o-silva-sequences-aligned "${RAW_DIR}/silva-138.2-ssu-nr99-aligned-placeholder.qza" \
      --o-silva-taxonomy "${RAW_DIR}/silva-138.2-ssu-nr99-tax.qza"
    rm -f "${RAW_DIR}/silva-138.2-ssu-nr99-aligned-placeholder.qza"
  fi

  if [ ! -s "${RAW_DIR}/silva-138.2-ssu-nr99-seqs-clean.qza" ]; then
    echo "[refs] Reverse-transcribing and culling degenerate/homopolymer SILVA 138.2 sequences..."
    micromamba run -n qiime2-2026.10 qiime rescript reverse-transcribe \
      --i-rna-sequences "${RAW_DIR}/silva-138.2-ssu-nr99-rna-seqs.qza" \
      --o-dna-sequences "${RAW_DIR}/silva-138.2-ssu-nr99-seqs.qza"

    micromamba run -n qiime2-2026.10 qiime rescript cull-seqs \
      --i-sequences "${RAW_DIR}/silva-138.2-ssu-nr99-seqs.qza" \
      --p-n-jobs 2 \
      --o-clean-sequences "${RAW_DIR}/silva-138.2-ssu-nr99-seqs-clean.qza"
  fi

  echo "[refs] Extracting V4 (515F-806R) amplicons from SILVA 138.2..."
  micromamba run -n qiime2-2026.10 qiime feature-classifier extract-reads \
    --i-sequences "${RAW_DIR}/silva-138.2-ssu-nr99-seqs-clean.qza" \
    --p-f-primer "GTGYCAGCMGCCGCGGTAA" \
    --p-r-primer "GGACTACNVGGGTWTCTAAT" \
    --p-min-length 200 \
    --p-max-length 350 \
    --p-n-jobs 2 \
    --o-reads "${RAW_DIR}/silva-138.2-ssu-nr99-seqs-515-806.qza" \
    --o-read-extraction-stats "${RAW_DIR}/silva-138.2-ssu-nr99-extract-stats.qza"

  echo "[refs] Dereplicating SILVA 138.2 V4 amplicons (uniq mode)..."
  micromamba run -n qiime2-2026.10 qiime rescript dereplicate \
    --i-sequences "${RAW_DIR}/silva-138.2-ssu-nr99-seqs-515-806.qza" \
    --i-taxa "${RAW_DIR}/silva-138.2-ssu-nr99-tax.qza" \
    --p-mode "uniq" \
    --o-dereplicated-sequences "${RAW_DIR}/silva-138.2-ssu-nr99-seqs-515-806-derep.qza" \
    --o-dereplicated-taxa "${RAW_DIR}/silva-138.2-ssu-nr99-tax-515-806-derep.qza"

  # Remove large full-length intermediates to keep disk footprint tidy
  rm -f "${RAW_DIR}/silva-138.2-ssu-nr99-rna-seqs.qza" \
        "${RAW_DIR}/silva-138.2-ssu-nr99-seqs.qza" \
        "${RAW_DIR}/silva-138.2-ssu-nr99-seqs-clean.qza"
fi

for pair in "${SILVA_ENV_PAIRS[@]}"; do
  env_name="${pair%%:*}"
  tag="${pair##*:}"
  out_qza="${REFS_DIR}/silva-138.2-515-806-nb-${tag}.qza"
  if [ ! -s "${out_qza}" ]; then
    echo "[refs] Fitting SILVA 138.2 V4 NB classifier (${env_name})..."
    micromamba run -n "${env_name}" qiime feature-classifier fit-classifier-naive-bayes \
      --i-reference-reads "${RAW_DIR}/silva-138.2-ssu-nr99-seqs-515-806-derep.qza" \
      --i-reference-taxonomy "${RAW_DIR}/silva-138.2-ssu-nr99-tax-515-806-derep.qza" \
      --o-classifier "${out_qza}"
  fi
done

echo "[refs] All V4 (515F-806R) Naive Bayes classifiers ready:"
ls -lh "${REFS_DIR}"/*.qza
