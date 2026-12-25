# Cover Letter — Submission to *Microbiome* (BMC / Springer Nature)

Dear Editors-in-Chief of *Microbiome*,

We are pleased to submit our Research Article entitled **"Hidden Sequence-Level Batches and Analytical Multiverse Variability Jointly Govern Reproducibility in Public 16S rRNA Microbiome Studies: A Repository Audit and 1,440-Specification Benchmark"** for consideration in *Microbiome*.

### Core Advances for the *Microbiome* Readership
*Microbiome* has led community standards in differential abundance benchmarking and experimental rigor. Our study bridges two previously disconnected pillars of microbiome reproducibility—public BioSample curation and end-to-end analytical multiverse modeling:
- **Repository & Native XML Audit (8,783 BioSamples + 400 Native XMLs):** Demonstrates that canonical MIxS `host_disease` tags are populated in just 1.0% of human BioSample XMLs (2.17% BioProject-weighted), separating non-standard tag burial (27.0%) from complete clinical omission (72.0%).
- **Two-Layer Batch Forensics, PERMDISP & Sub-Cohort Disentanglement:** Identifies an undocumented read-length split in 82.2% of ASD samples in `PRJNA642975` compounded by a 2018-versus-2019 wave that severely inflated apparent community dysbiosis (`19.50%` Aitchison $R^2$) and doubled dispersion (`betadisper` $F = 384.17$). Both full-rank `M2` adjustment and dispersion-clean `250 bp`-only restriction (n = 49; `betadisper` $p = 0.824$) extinguished reported *Bacteroides* depletion (96.7% to 0.0%) and confirmed *Akkermansia* depletion, while 2019-only (n = 16) and short-only (n = 37) contrasts separated pure read-length (`24.08%–37.39%`) from pure collection-year (`16.05%–16.96%`) variance.
- **Regime Inversion & Four-Stage Minimal Multiverse Protocol (Native $\log_2\text{FC}$ & Rank-$\eta^2$):** Establishes context-dependent regime inversion in which multivariable DAA estimator choice (`ALDEx2`, `ANCOM-BC2`, `DESeq2`, `LinDA`, `MaAsLin2`) leads uniform `PRJEB34168` (33.99%; 34.86% rank-$\eta^2$; categorical year curation 20.97%) whereas metadata/batch curation dominates `PRJNA642975` (43.72%; 43.41% rank-$\eta^2$), with `QIIME 2` versioning at 0.00%—translated directly into an actionable four-stage curation and 8–16-specification minimal multiverse protocol (Box 1).

### Declarations and Springer Nature AI Transparency
All data, locked environments, unit-tested scripts, and SHA256 checksums are openly archived on GitHub (`https://github.com/hakubishin014/microbiome-multiverse-audit`) and Zenodo (`https://doi.org/10.5281/zenodo.25087010`) for full reproducibility. As disclosed in the Declarations section, Google Antigravity (powered by Google Gemini models, November–December 2026) assisted with script engineering, unit testing, and English language editing under full human verification. This manuscript is original and is not under review elsewhere.

Sincerely,

Shoji Nishimura (Corresponding Author, on behalf of Sora Kato and Shoji Nishimura)
Faculty of Human Sciences, Waseda University, 2-579-15 Mikajima, Tokorozawa, Saitama 359-1192, Japan
ORCID: https://orcid.org/0000-0001-5975-2002 | Email: kickaha@waseda.jp
