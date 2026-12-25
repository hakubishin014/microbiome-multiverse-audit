# Reproducibility & Computational Provenance Manifest (`REPRODUCIBILITY.md`)

This document provides the complete computational provenance required to reproduce every table, statistical test, sensitivity experiment, and figure in the unified flagship research article (`manuscript/unified_manuscript.md`, formatted for *GigaScience*, *Microbiome*, and *mSystems*) for GitHub and Zenodo archival.

---

## 1. Reference Hardware & Memory Guardrails

- **Host Machine**: 14-inch Apple Silicon M4 MacBook Pro (`arm64`), macOS 26.5.2, 16 GB unified memory (10 CPU cores), Rosetta 2 enabled.
- **Effective RAM Cap**: Strictly enforced **14 GB** working memory limit (`RAM_CAP_MB = 14336.0`).
  - `qiime dada2 denoise-paired`: `--p-n-threads 4`
  - `qiime deblur denoise-16S`: `--p-jobs-to-start 2`
  - `qiime vsearch merge-pairs` / `cluster-features-de-novo`: `--p-threads 4`
  - `qiime feature-classifier classify-sklearn`: `--p-n-jobs 1 --p-reads-per-batch 2000`
- **Observed Peak Memory (`results/resource_logs/multiverse_resource_log.jsonl`)**:
  - Total primary pipeline steps logged: `106` (serial execution across 48 conditions, `6.25` compute hours).
  - Global maximum peak RSS: **`6,128.49 MB` (`5.98 GiB`)** during `PRJNA642975_C11_classify_silva-138` (`qiime2-2026.10`).
  - Steps exceeding 14 GB cap: **`0 / 106`**.
- **External Storage Strategy**: All `micromamba` environments, raw FASTQs (`1.365 GB`), V4 classifiers (`308 MB`), and QIIME 2 intermediates (`5.2 GB`) reside on an external APFS volume mounted via a space-free symlink (`$HOME/.bioinfo_mamba -> <REPO_ROOT>/.micromamba`) to protect POSIX `#!` shebangs and internal SSD space.

---

## 2. Locked Software Environments

Exact installed versions are recorded in `results/resource_logs/qiime2_env_versions.txt` and `results/resource_logs/daa_env_versions.txt`:

| Environment | Architecture | Specification File | Key Package Versions |
| --- | --- | --- | --- |
| `qiime2-2026.10` | `osx-64` (Rosetta 2) | `envs/qiime2-2026.10-osx64.yml` | `rachis 2026.10.1`, `Python 3.12.16`, `dada2 1.38.0`, `deblur 2026.10.0`, `vsearch 2.30.4`, `rescript 2026.10.1`, `scikit-learn 1.7.1` |
| `qiime2-2024.5` | `osx-64` (Rosetta 2) | `envs/qiime2-2024.5-osx64.yml` | `QIIME 2 2024.5.1`, `Python 3.9.19`, `dada2 1.30.0`, `deblur 2024.5.0`, `vsearch 2.22.1`, `rescript 2024.5.1`, `scikit-learn 1.4.2` |
| `daa-stats` | Native `osx-arm64` | `envs/daa-stats.yml` | `R 4.4`, `ALDEx2`, `ANCOMBC` (`CVXR 1.0-15`), `DESeq2 1.46.0`, `LinDA`, `MaAsLin2` (`TSS+LOG+LM`), `vegan 2.7.5`, `lme4 2.0.6`, `Python 3.12`, `numpy 2.5.5`, `pandas 3.1.1`, `scipy 1.18.1`, `statsmodels 0.15.0`, `matplotlib 3.11.2`, `seaborn 0.13.2` |

---

## 3. Random Seed Registry

All stochastic algorithms and sampling steps use explicit, fixed random seeds:

| Stage / Tool | Seed | Location |
| --- | --- | --- |
| Tier 1 Native BioSample XML Stratified Sampling (`n = 400`, `100` per cohort) | `seed = 42` | `scripts/09b_audit_biosample_xml_sample.py` |
| `vegan::adonis2` PERMANOVA & `vegan::betadisper` PERMDISP (999 permutations, Bray-Curtis & Aitchison) | `seed = 42` | `scripts/06b_daa_methods.R` / `scripts/09_run_revision_experiments.py` |
| `ALDEx2::aldex.clr` (128 Dirichlet Monte Carlo instances) | `seed = 42` | `scripts/06b_daa_methods.R` |
| `ANCOMBC::ancombc2` | `seed = 42` | `scripts/06b_daa_methods.R` |
| `DADA2` error-rate learning & denoising | QIIME 2 plugin default (`100` / deterministic subsetting per version) | `scripts/04_run_multiverse_m4.py` |

---

## 4. End-to-End Execution Order

```bash
# 1. Bootstrap isolated environments & build V4 (515F-806R) Naive Bayes classifiers
bash envs/setup_qiime2_m4.sh
bash envs/fetch_v4_classifiers.sh --build-all
bash envs/setup_daa_env.sh

# 2. Tier 1 public metadata ingestion (8,783 BioSamples / 407 BioProjects), 400-sample native XML audit, & DOI audit
python3 scripts/01_fetch_tier1_metadata.py
python3 scripts/02_audit_metadata.py --run-tier1 --run-tier2
python3 scripts/09b_audit_biosample_xml_sample.py

# 3. Tier 2 paired-end FASTQ acquisition (151 samples / 302 MD5-verified files, 1.365 GB)
bash scripts/03_fetch_tier2_fastq.sh PRJEB34168 PRJNA642975

# 4. Primary 48-condition serial Multiverse (M4 14 GB guardrails) & Colab-ready TSV export
python3 scripts/04_run_multiverse_m4.py
python3 scripts/05_export_tables.py --bioprojects PRJEB34168 PRJNA642975

# 5. Secondary 1,440-spec Multiverse DAA (ALDEx2, ANCOM-BC2, DESeq2, LinDA, MaAsLin2), 288 PERMANOVA,
#    336 PERMDISP (betadisper), sub-cohort sensitivity (250bp, 2019-only, short-year, CC), & REML singularity diagnostic
python3 scripts/06_run_multiverse_daa.py --workers 4
python3 scripts/09_run_revision_experiments.py --workers 4 --reml-diag

# 6. Three-Block Descriptive Orthogonal SS Decomposition (native LFC + rank-eta2 + omega2) & Figures 1–6
MPLCONFIGDIR="/tmp/mpl_bioinfo_cache" \
  .micromamba/envs/daa-stats/bin/python3 scripts/07_variance_partitioning_and_plots.py

# 7. Rebuild 3-journal variants, regenerate cryptographic manifest, and run full TDD suite (63 automated tests)
python3 scripts/10_build_journal_variants.py
python3 scripts/08_generate_repro_checksums.py
python3 -m unittest discover -s tests -v
```

---

## 5. Cryptographic Verification & Zenodo Deposit Checklist

- Verify integrity of all tracked scripts, specs, notebooks, tables, summaries, figures, and unified manuscript:
  ```bash
  shasum -a 256 -c CHECKSUMS.sha256
  ```
- Recommended Zenodo archive contents (`https://doi.org/10.5281/zenodo.25087010`; compact ~55 MB `.tar.gz` / ~295 MB uncompressed bundle excluding re-downloadable `.micromamba/`, `data/raw_fastq/`, `data/qiime2_work/`, and `refs/`):
  - `README.md`, `REPRODUCIBILITY.md`, `LICENSE`, `CHECKSUMS.sha256`, `MANIFEST.tsv`, `ZENODO_METADATA.json`, `envs/*.{yml,sh}`, `scripts/`, `tests/`, `docs/`, `manuscript/`, `notebooks_colab/`, `data/tier1_metadata/`, `data/tier2_metadata/`, `results/` (all 48 primary genus/ASV tables, DAA/PERMANOVA/PERMDISP/sensitivity/REML outputs, BioSample XML & DOI audit ledgers, resource logs, and Figures 1–6).
