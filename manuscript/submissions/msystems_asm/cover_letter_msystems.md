# Cover Letter — Submission to *mSystems* (American Society for Microbiology)

Dear Editor-in-Chief and Editorial Board of *mSystems*,

Please find enclosed our Research Article manuscript entitled **"Hidden Sequence-Level Batches and Analytical Multiverse Variability Jointly Govern Reproducibility in Public 16S rRNA Microbiome Studies: A Repository Audit and 1,440-Specification Benchmark"** for consideration for publication in *mSystems*.

### Scientific Significance and Fit With *mSystems*
Secondary reuse of public 16S rRNA archives is central to systems microbiology, yet non-replication is widespread. Prior benchmarks have examined repository metadata quality or differential abundance tools separately. Here, we connect a repository-scale audit of 8,783 unique BioSamples (paired with direct parsing of 400 native BioSample XML documents) to an exhaustive 1,440-specification end-to-end multiverse benchmark across two contrasting clinical gut cohorts (`PRJEB34168` and `PRJNA642975`):
1. **Native XML vs. API Indexing Audit (Sample & BioProject Levels):** Direct XML parsing shows that canonical MIxS `host_disease` tags appear in only 1.0% of human records (2.17% BioProject-weighted across 92 studies), while 27.0% bury labels in non-standard tags/titles and 72.0% omit them entirely.
2. **Forensic FASTQ & Compound Temporal Batch Disentanglement:** Raw read profiling uncovered an undocumented 184–190 bp versus 250 bp primer/read-length split in 82.2% of autism cases in `PRJNA642975`, compounded by a 2018-versus-2019 collection wave. Full `M2` adjustment and homogeneous `250 bp`-only restriction (n = 49; homogeneous `betadisper` $p = 0.824$) both abolished reported *Bacteroides* depletion (96.7% to 0.0%) and reversed *Akkermansia* to depletion, while year-matched 2019-only ASD contrasts (n = 16) confirmed 24.08%–37.39% community variance and -2.96 $\log_2\text{FC}$ *Bacteroides* depletion from read length alone.
3. **Regime Inversion & Four-Stage Minimal Multiverse Protocol (Native $\log_2\text{FC}$ & Rank-$\eta^2$):** Replacing singular two-level REML models with three strictly balanced orthogonal factorial blocks covering all 24 pipelines establishes context-dependent regime inversion: DAA estimator choice leads variance in uniform `PRJEB34168` (33.99%; 34.86% rank-$\eta^2$; categorical temporal control 20.97%), whereas metadata and batch curation dominate `PRJNA642975` (43.72%; 43.41% rank-$\eta^2$), and QIIME 2 upgrades (`2024.5` to `2026.10`) contribute 0.00%—operationalized into an executable four-stage curation and 8–16-specification minimal multiverse protocol (Box 1).

### Open Science and ASM Generative AI Disclosure
All primary tables, 1,440 multivariable DAA outputs, conda lockfiles, unit tests, and Colab notebooks are openly available via GitHub (`https://github.com/hakubishin014/microbiome-multiverse-audit`) and Zenodo (`https://doi.org/10.5281/zenodo.25087010`; `REPRODUCIBILITY.md`, `CHECKSUMS.sha256`). In accordance with ASM policy, we disclose in the Acknowledgments and here that the Google Antigravity environment powered by Google Gemini models (November–December 2026) assisted with pipeline engineering, unit-test automation, and English prose polishing; all data, code, statistical outputs, and references were independently verified by the authors.

This manuscript is original, is not under consideration elsewhere, and has been approved by all authors.

Sincerely,

Shoji Nishimura (Corresponding Author, on behalf of Sora Kato and Shoji Nishimura)
Faculty of Human Sciences, Waseda University, 2-579-15 Mikajima, Tokorozawa, Saitama 359-1192, Japan
ORCID: https://orcid.org/0000-0001-5975-2002 | Email: kickaha@waseda.jp
