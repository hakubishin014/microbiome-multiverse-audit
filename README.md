# Microbiome Uncertainty Study: Repository Metadata Audit, Hidden FASTQ Batch Forensics & 1,440-Specification Multiverse Benchmark

**Authors:** Sora Kato$^1$ (`https://orcid.org/0009-0006-7824-3266`) and Shoji Nishimura$^{2,*}$ (`https://orcid.org/0000-0001-5975-2002`)  
**Affiliations:** $^1$Graduate School of Human Sciences, Waseda University; $^2$Faculty of Human Sciences, Waseda University, Tokorozawa, Saitama, Japan  
**Correspondence:** Shoji Nishimura (`kickaha@waseda.jp`)  
**GitHub Repository:** `https://github.com/hakubishin014/microbiome-multiverse-audit`  
**Permanent Zenodo Data & Code Archive:** `https://doi.org/10.5281/zenodo.25087010`  
**License:** MIT License (code & scripts) / CC-BY-4.0 (curated tables & derived datasets)

End-to-end reproducible codebase, curated metadata tables, primary genus/ASV matrices, multivariable statistical outputs, PERMDISP (`betadisper`) diagnostics, compound-batch sub-cohort sensitivity analyses, publication figures, Google Colab notebooks, and unified flagship research manuscript (`manuscript/unified_manuscript.md`, formatted for ***GigaScience*** [OUP], ***Microbiome*** [BMC], ***mSystems*** [ASM], and **bioRxiv**).

---

## Key Empirical Highlights

- **Tier 1 Public Repository Audit (`n = 8,783` unique BioSamples / `407` BioProjects) + Native BioSample XML Verification (`n = 400` stratified samples)**:
  - Standardized ENA `read_run` mean MIxS-12 compliance = **56.77%** sample-level / **57.91%** BioProject-weighted across 407 studies (`geo_loc_name` pseudo-missing = `10.93%`; `country` Shannon entropy = `5.36` bits / `339` variants; `1.21%` coordinate-country mismatches; median submission lag `1,457.5` days).
  - Direct native BioSample XML parsing across `200` human samples (92 human BioProjects) showed that canonical MIxS `host_disease` tags were populated in **only `1.0%` (`2/200`; `2.17%` BioProject-weighted)** of records, while **`27.0%` (`54/200`; `26.09%` BioProject-weighted)** buried clinical labels in non-standard XML keys/titles and **`72.0%` (`144/200`; `71.74%` BioProject-weighted)** omitted clinical status completely.
- **Sequence-Level Batch Forensics, PERMDISP & Two-Layer Compound Batch Disentanglement (`PRJEB34168` [MS vs. Healthy, n = 65] & `PRJNA642975` [ASD vs. NT, n = 86])**:
  - Uncovered a two-layer compound batch in `PRJNA642975`: an undocumented FASTQ read-length and 515F primer-trimming split (`82.2%` [`37/45`] of ASD cases at `184–190 bp` vs. `100.0%` [`41/41`] of NT controls at `250 bp`) compounded by a `2018`-versus-`2019` collection wave that doubled multivariate dispersion (`betadisper` Aitchison $F = 384.17$, 100.0% significant).
  - Both full-cohort batch + categorical-year adjustment (`M2`, `n = 86`: disease PERMANOVA $R^2$ `10.45% / 19.50%` $\rightarrow$ **`1.48% / 0.84%`**, **`0.0%` significant** across 24 pipelines) and **homogeneous `250 bp`-only restriction (`n = 49`: `8` ASD vs. `41` NT; homogeneous `betadisper` $p = 0.824$)** abolished published *Bacteroides* (`96.7%` $\rightarrow$ **`0.0%`**) and *Faecalibacterium* (`96.7%` $\rightarrow$ **`0.0%`**) depletion and inverted *Akkermansia* and *Prevotella* from apparent ASD enrichment to depletion.
  - Disentangling within-ASD contrasts separated **Layer 1 (Pure Read-Length Truncation, `ASD 2019 Only`, n = 16)**: **`24.08%` Bray-Curtis (`betadisper` 0.0% sig) / `37.39%` Aitchison (`100%` sig)**, collapsing *Bacteroides* (`-2.96` $\log_2\text{FC}$, `78.3%` sig; `-3.13`, `99.2%` sig in year-adjusted `n = 45`) and exploding *Acinetobacter* (`+4.10`, `91.7%` sig), from **Layer 2 (Pure 2018-vs-2019 Collection Wave, `ASD Short Only`, n = 37)**: **`16.96%` BC / `16.05%` Aitchison (`100%` sig)**, inflating *Akkermansia* (`+3.57`), *Prevotella* (`+2.75`), and *Bacteroides* (`+2.65`).
- **End-to-End 7-Axis Multiverse (`48` primary pipelines [max RSS `5.98 GiB` < `14 GB` cap] × Harmonized `M0`/`M1`/`M2` [categorical `collection_year`] × `5` Multivariable DAA [`ALDEx2`, `ANCOM-BC2`, `DESeq2`, `LinDA`, `MaAsLin2`] × `2` Prevalence = `1,440/1,440` converged specs)**:
  - **Three-Block Descriptive Orthogonal Sum-of-Squares Decomposition (Native $\log_2\text{FC}$, Nonparametric Rank-$\eta^2$, $\omega^2$, all 15 two-way pairs; replacing `96.2%` singular REML models)** revealed a sharp two-cohort inversion: **DAA Method** led variance in technically uniform `PRJEB34168` (**`33.99%` native / `34.86%` rank-$\eta^2$**; categorical temporal curation **`20.97%`**; pairwise Jaccard `0.065`), whereas **Metadata & Batch Curation** dominated `PRJNA642975` (**`43.72%` native / `43.41%` rank-$\eta^2$**; DAA Method **`19.51%`**; Spearman $\rho = 0.423$).
  - **All 15 Two-Way Interactions** accounted for **`21.20%–32.14%`** of orthogonal variance, while **QIIME 2 version (`2026.10` vs. `2024.5`, Block 3)** accounted for **`0.00%`** (`Jaccard ≥ 0.997`).
  - **100.0% extremal significance-flip rate** (`369/369` and `2,513/2,513` ever-significant genera); **`17.07%` (`63/369`)** and **`13.05%` (`328/2,513`)** statistically significant directional sign-flip rates; **`+0.145` to `+0.149`** cross-database Jaccard gain after stripping `Greengenes2` clade suffixes.

---

## Repository Structure

```text
.
├── README.md                                  # Project overview & empirical summary
├── REPRODUCIBILITY.md                         # Hardware guardrails, locked envs, seeds & execution order
├── CHECKSUMS.sha256                           # Cryptographic SHA256 manifest of all tracked artifacts
├── docs/
│   ├── literature_review.md                   # 2022–2026 review across repository audits, DBs & DAA
│   ├── candidate_bioprojects.md               # Audited ENA/NCBI Tier 2 BioProject candidates
│   └── references.bib                         # 36 live Crossref/EuropePMC DOI-verified BibTeX entries
├── Template_for_GigaScience_Journal_Manuscript_Submissions/
│   ├── main.tex                               # Official OUP GigaScience LaTeX manuscript (oup-contemporary.cls)
│   ├── paper-refs.bib                         # 36 DOI-verified BibTeX entries (vancouver-authoryear.bst)
│   └── fig1..fig6.pdf                         # Top-level vector figures for Overleaf & Editorial Manager
├── manuscript/
│   ├── unified_manuscript.md                  # Canonical master manuscript (Pandoc [@key] format)
│   ├── SUBMISSION_DIFF_GUIDE.md               # Side-by-side diff matrix & pre-upload checklist (3 journals)
│   ├── submissions/
│   │   ├── msystems_asm/                      # ASM mSystems package (<=250w unstruct. Abs + <=150w Importance + CL)
│   │   ├── microbiome_bmc/                    # BMC Microbiome package (<=350w struct. Abs + BMC Declarations + CL)
│   │   └── gigascience_oup/                   # OUP GigaScience MD + Cover Letter + GigaScience_Overleaf_Submission.zip
│   └── archive_split_drafts/                  # Archived preliminary two-paper drafts
├── envs/                                      # Locked conda/micromamba specs (QIIME 2 2026.10, 2024.5, daa-stats)
├── scripts/
│   ├── 01_fetch_tier1_metadata.py             # ENA Portal Tier 1 ingestion (8,783 BioSamples)
│   ├── 02_audit_metadata.py                   # Tier 1 3-axis audit + Tier 2 metadata builder
│   ├── 03_fetch_tier2_fastq.sh                # MD5-verified ENA paired-end FASTQ downloader
│   ├── 04_run_multiverse_m4.py                # Serial M4 48-condition runner + peak RSS telemetry
│   ├── 05_export_tables.py                    # Genus/ASV exporter & canonical taxonomy harmonizer
│   ├── 06b_daa_methods.R                      # R engine: 5 multivariable DAA methods + PERMANOVA
│   ├── 06_run_multiverse_daa.py               # Checkpointed 1,440-spec DAA + 288 PERMANOVA orchestrator
│   ├── 07_variance_partitioning_and_plots.py  # 3-Block Orthogonal SS (native LFC + rank-eta2) & Figures 1–6
│   ├── 08_generate_repro_checksums.py         # Deterministic CHECKSUMS.sha256 generator
│   ├── 09_run_revision_experiments.py         # Sub-cohort sensitivity, PERMDISP, dropout & REML singularity diag
│   ├── 09b_audit_biosample_xml_sample.py      # 400-sample native BioSample XML audit & 36-DOI verifier
│   ├── 10_build_journal_variants.py           # Deterministic 3-journal Markdown & cover-letter builder
│   └── 11_build_gigascience_latex.py          # Official GigaScience LaTeX (main.tex) & Overleaf ZIP builder
├── notebooks_colab/                           # 3 Google Colab notebooks reproducing secondary analyses & plots
├── results/
│   ├── primary_tables/                        # 48 conditions x 4 TSVs (168 MB) + multiverse_index.csv
│   ├── multiverse_daa/                        # 1,440 DAA, 288 PERMANOVA, 336 betadisper, 3-Block VP & REML diag
│   ├── sensitivity_experiments/               # 250bp-only, 2019-only, short-year, ASD-batch, & CC results
│   ├── resource_logs/                         # Locked versions, download logs, peak RSS JSONL
│   └── figures/                               # Figures 1–6 (300 DPI PNG + vector PDF)
└── tests/                                     # Full TDD & manuscript QA suite (63 automated tests)
```

---

## Quickstart Reproduction, Raw Data Accessions & Checksum Verification

### 1. Verify Integrity & Automated Unit Tests
```bash
shasum -a 256 -c CHECKSUMS.sha256
python3 -m unittest discover -s tests -v
```

### 2. Raw Sequencing Data Accessions (ENA / NCBI SRA)
Third-party raw paired-end Illumina 16S rRNA V4 FASTQ files (`151` clinical samples, `302` gzipped files, `1.365 GB`) are retrieved directly with MD5 checksum verification from ENA/SRA:
- **Cohort 1 (Multiple Sclerosis vs. Healthy Controls, `n = 65`):** BioProject `PRJEB34168` (`ERP117035`)
- **Cohort 2 (Autism Spectrum Disorder vs. Neurotypical Controls, `n = 86`):** BioProject `PRJNA642975` (`SRP269299`)

```bash
bash scripts/03_fetch_tier2_fastq.sh PRJEB34168 PRJNA642975
```

### 3. Full Derived Matrices & Permanent Archive (`Zenodo`)
All 48 exported primary genus/ASV matrices (`results/primary_tables/`), Tier 1 8,783-BioSample metadata audit tables (`data/tier1_metadata/`), 400-sample native BioSample XML ledger, 1,440 multivariable DAA outputs, 720 PERMANOVA models, and 336 PERMDISP evaluations are permanently archived on Zenodo at **`https://doi.org/10.5281/zenodo.25087010`**.

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for complete step-by-step execution instructions.
