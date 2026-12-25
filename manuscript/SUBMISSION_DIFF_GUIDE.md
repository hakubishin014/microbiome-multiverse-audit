# Three-Journal Submission Differential Guide (`SUBMISSION_DIFF_GUIDE.md`)

All three submission-ready packages in `manuscript/submissions/` are generated deterministically from the canonical master manuscript (`manuscript/unified_manuscript.md`) and DOI-verified BibTeX database (`docs/references.bib`, 36 entries) via `scripts/10_build_journal_variants.py`.

---

## 1. Side-by-Side Journal Comparison Matrix

| Dimension | ***mSystems* (ASM)** | ***Microbiome* (BMC)** | ***GigaScience* (OUP)** |
| --- | --- | --- | --- |
| **Submission Directory** | `manuscript/submissions/msystems_asm/` | `manuscript/submissions/microbiome_bmc/` | `manuscript/submissions/gigascience_oup/` |
| **Manuscript File** | `manuscript_msystems.md` (14700 words) | `manuscript_microbiome.md` (14658 words) | `manuscript_gigascience.md` (15096 words) |
| **Cover Letter File** | `cover_letter_msystems.md` | `cover_letter_microbiome.md` | `cover_letter_gigascience.md` |
| **Abstract Structure** | **Unstructured** (single paragraph) | **Structured** (`Background` / `Results` / `Conclusions`) | **Structured** (`Background` / `Results` / `Conclusions`) |
| **Abstract Word Cap (Actual)** | $\le 250$ words (**235 words**) | $\le 350$ words (**294 words**) | $\le 250$ words (**245 words**) |
| **`Importance` Box** | **Required**, $\le 150$ words (**133 words**) | **Omitted** (not used by BMC) | **Omitted** (not used by OUP) |
| **Main Section Order** | `Introduction` $\rightarrow$ `Results` $\rightarrow$ `Discussion` $\rightarrow$ `Materials and Methods` | `Background` $\rightarrow$ `Methods` $\rightarrow$ `Results` $\rightarrow$ `Discussion` $\rightarrow$ `Conclusions` | `Background` $\rightarrow$ `Data Description` $\rightarrow$ `Analyses` $\rightarrow$ `Discussion` $\rightarrow$ `Potential implications` $\rightarrow$ `Methods` |
| **Table & Box Numbering** | `Box 1` (Four-Stage Protocol) + sequential `Table 1`–`Table 5` (`Results` `1–4`, `Methods` `5`) | `Box 1` (Four-Stage Protocol) + sequential `Table 1`–`Table 5` (`Methods` `1`, `Results` `2–5`) | `Box 1` (Four-Stage Protocol) + sequential `Table 1`–`Table 5` (`Analyses` `1–4`, `Methods` `5`) |
| **Software Metadata Section** | Integrated in `Materials and Methods` + `Data Availability` | Integrated in `Methods` + `Declarations` | Dedicated `Availability of source code and requirements` |
| **Reference Style** | Numbered `[1]`–`[36]` in citation order with full DOIs | Numbered `[1]`–`[36]` in citation order with full DOIs | Numbered `[1]`–`[36]` in citation order with full DOIs |
| **GenAI Disclosure Policy** | ASM disclosure in `Acknowledgments` + Cover Letter | Springer Nature / BMC disclosure in `Declarations` + Cover Letter | **OUP 3-Point Disclosure** (tool/model + November–December 2026, exact sections/tasks, human audit) in **both** `Declarations` & Cover Letter + portal checkbox |

---

## 2. Final Pre-Upload Checklist (Before Uploading to bioRxiv or Journal Portal)

1. **Publish Clean GitHub Release & Reserved Zenodo Record:**
   - Push `release_staging/github_clean/` to `https://github.com/hakubishin014/microbiome-multiverse-audit` and upload `release_staging/zenodo_archive_v1.0.0.tar.gz` to the reserved Zenodo record (`https://doi.org/10.5281/zenodo.25087010`).
   - Both confirmed URLs are already synchronized across `manuscript/unified_manuscript.md`, all three journal variants, `main.tex`, `preprint.tex`, `README.md`, and `ZENODO_METADATA.json`.
2. **Verified Author Metadata & Affiliations:**
   - Populated across all editions: **Sora Kato** (`0009-0006-7824-3266`, Graduate School of Human Sciences, Waseda University; `S.K.`) and **Shoji Nishimura** (`0000-0001-5975-2002`, Faculty of Human Sciences, Waseda University, corresponding author `kickaha@waseda.jp`; `S.N.`).
3. **High-Resolution Vector Figures (`results/figures/fig1..fig6.pdf` / `.png`):**
   - Upload `fig1_tier1_metadata_audit.pdf` through `fig6_variance_partitioning.pdf` (vector Type-42 TrueType fonts embedded) or 300 DPI `.png` files according to the submission portal's figure uploader.
4. **Portal AI Disclosure Checkbox (Especially OUP *GigaScience*):**
   - When submitting to *GigaScience*, ensure the Generative AI declaration checkbox in the online submission system matches the verbatim 3-point statement already included in `manuscript_gigascience.md` and `cover_letter_gigascience.md`.
