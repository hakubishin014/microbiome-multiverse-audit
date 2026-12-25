#!/usr/bin/env python3
"""Build and audit non-destructive, publication-ready upload bundles in `release_staging/`:
1. `release_staging/github_clean/` — Clean public GitHub repository copy (< 50 MB per file, zero raw FASTQ / .qza / .log / local paths).
2. `release_staging/zenodo_bundle/` — Complete Data Availability archival bundle (including Tier 1 8,783-BioSample tables and all 48 primary genus/ASV matrices) + `MANIFEST.tsv` + `ZENODO_METADATA.json`.
3. `release_staging/zenodo_archive_v1.0.0.tar.gz` + `.sha256`.

Does NOT modify or delete any working file in the main repository.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import shutil
import tarfile
from pathlib import Path
from typing import Dict, List

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
STAGING_ROOT = PROJECT_ROOT / "release_staging"
GITHUB_DIR = STAGING_ROOT / "github_clean"
ZENODO_DIR = STAGING_ROOT / "zenodo_bundle"
ZENODO_TAR = STAGING_ROOT / "zenodo_archive_v1.0.0.tar.gz"
ZENODO_TAR_SHA = STAGING_ROOT / "zenodo_archive_v1.0.0.tar.gz.sha256"

ZENODO_DOI = "10.5281/zenodo.25087010"
ZENODO_DOI_URL = f"https://doi.org/{ZENODO_DOI}"
GITHUB_REPO_URL = "https://github.com/hakubishin014/microbiome-multiverse-audit"

MIT_LICENSE_TEXT = """MIT License

Copyright (c) 2026 Sora Kato and Shoji Nishimura (Waseda University)

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

---
Data & Curated Metadata Licensing Note:
All original analysis scripts, R/Python engines, and test suites are licensed under the MIT License above.
Derived tables, curated metadata ledgers, multiverse statistical summaries, and manuscript figures are
shared under the Creative Commons Attribution 4.0 International License (CC BY 4.0). Underlying public
sequencing reads remain subject to their original ENA / NCBI SRA repository terms (PRJEB34168, PRJNA642975).
"""

GITIGNORE_TEXT = """# OS & Python caches
.DS_Store
__pycache__/
*.py[cod]
.pytest_cache/

# Local micromamba / conda environments
.micromamba/
.bioinfo_mamba/

# Re-downloadable raw sequencing FASTQs, QIIME 2 artifacts & V4 classifiers
data/raw_fastq/
data/qiime2_work/
data/tier1_metadata/tier1_samples.jsonl
data/tier1_metadata/tier1_samples.tsv
refs/*.qza
refs/raw_db/

# Large primary matrices & execution caches (archived permanently on Zenodo: 10.5281/zenodo.25087010)
results/primary_tables/PRJEB34168/
results/primary_tables/PRJNA642975/
results/multiverse_daa/unit_cache/
results/sensitivity_experiments/cache/

# LaTeX compilation intermediates & logs
*.aux
*.bbl
*.blg
*.fdb_latexmk
*.fls
*.lob
*.log
*.out
*.synctex.gz

# Non-destructive release staging directory
release_staging/
"""


def _sanitize_copied_text(rel_posix: str, text: str) -> str:
    """Replace local workspace and home prefixes in copied provenance/manifest files without touching originals."""
    ws_prefix = PROJECT_ROOT.as_posix().rstrip("/") + "/"
    home_prefix = Path.home().as_posix().rstrip("/")
    if rel_posix.endswith("manifest_pe33.tsv"):
        return text.replace(ws_prefix, "$PWD/").replace(home_prefix, "$HOME")
    if rel_posix in {
        "data/tier1_metadata/tier1_fetch_summary.json",
        "results/multiverse_daa/daa_run_summary.json",
        "results/resource_logs/tier2_download_log.json",
        "results/resource_logs/multiverse_resource_log.jsonl",
        "results/resource_logs/qiime2_env_versions.txt",
        "results/resource_logs/daa_env_versions.txt",
    }:
        return text.replace(ws_prefix, "").replace(home_prefix, "$HOME")
    return text


def _copy_rel(rel_posix: str, dst_root: Path) -> None:
    src = PROJECT_ROOT / rel_posix
    if not src.is_file():
        raise FileNotFoundError(f"Required release file missing: {src}")
    dst = dst_root / rel_posix
    dst.parent.mkdir(parents=True, exist_ok=True)
    if rel_posix.endswith(
        (
            "manifest_pe33.tsv",
            "tier1_fetch_summary.json",
            "daa_run_summary.json",
            "tier2_download_log.json",
            "multiverse_resource_log.jsonl",
            "qiime2_env_versions.txt",
            "daa_env_versions.txt",
        )
    ):
        raw = src.read_text(encoding="utf-8")
        dst.write_text(_sanitize_copied_text(rel_posix, raw), encoding="utf-8")
    else:
        shutil.copy2(src, dst)


def collect_github_rel_paths() -> List[str]:
    globs = [
        "README.md",
        "REPRODUCIBILITY.md",
        "envs/*.yml",
        "envs/*.sh",
        "scripts/*.py",
        "scripts/*.R",
        "scripts/*.sh",
        "tests/*.py",
        "docs/*.md",
        "docs/*.bib",
        "notebooks_colab/*.ipynb",
        "manuscript/unified_manuscript.md",
        "manuscript/SUBMISSION_DIFF_GUIDE.md",
        "manuscript/archive_split_drafts/*.md",
        "manuscript/submissions/msystems_asm/*.md",
        "manuscript/submissions/microbiome_bmc/*.md",
        "manuscript/submissions/gigascience_oup/manuscript_gigascience.md",
        "manuscript/submissions/gigascience_oup/cover_letter_gigascience.md",
        "manuscript/submissions/gigascience_oup/main_compiled.pdf",
        "manuscript/submissions/gigascience_oup/GigaScience_Overleaf_Submission.zip",
        "manuscript/submissions/preprint_biorxiv/preprint.tex",
        "manuscript/submissions/preprint_biorxiv/preprint_biorxiv.pdf",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/main.tex",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/preprint.tex",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/paper-refs.bib",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/oup-contemporary.cls",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/vancouver-authoryear.bst",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/gigascience-logo.pdf",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/oup.pdf",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/example-grid-100x100pt.png",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/example-image.png",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/fig*.pdf",
        "Template_for_GigaScience_Journal_Manuscript_Submissions/figures_preview/*.jpg",
        "data/tier2_metadata/tier2_metadata_diff_summary.json",
        "data/tier2_metadata/PRJEB34168/*",
        "data/tier2_metadata/PRJNA642975/*",
        "results/tier1_*.json",
        "results/tier1_*.csv",
        "results/reference_doi_audit.json",
        "results/primary_tables/multiverse_index.csv",
        "results/multiverse_daa/betadisper_all_results.csv",
        "results/multiverse_daa/daa_all_results.tsv.gz",
        "results/multiverse_daa/daa_run_summary.json",
        "results/multiverse_daa/m0_wilcoxon_clr_reference.tsv.gz",
        "results/multiverse_daa/multiverse_metrics_summary.json",
        "results/multiverse_daa/pairwise_concordance.csv",
        "results/multiverse_daa/permanova_all_results.csv",
        "results/multiverse_daa/reml_singularity_diagnostic.json",
        "results/multiverse_daa/sign_flip_genera.csv",
        "results/multiverse_daa/taxon_dropout_audit.csv",
        "results/multiverse_daa/variance_partitioning.csv",
        "results/multiverse_daa/variance_partitioning_blocks.csv",
        "results/multiverse_daa/variance_partitioning_interactions.csv",
        "results/sensitivity_experiments/sensitivity_*.json",
        "results/sensitivity_experiments/sensitivity_*.csv",
        "results/resource_logs/daa_env_versions.txt",
        "results/resource_logs/qiime2_env_versions.txt",
        "results/resource_logs/multiverse_resource_log.jsonl",
        "results/resource_logs/tier2_download_log.json",
        "results/figures/fig*.png",
        "results/figures/fig*.pdf",
    ]
    found = set()
    for pat in globs:
        for p in PROJECT_ROOT.glob(pat):
            if p.is_file() and not p.name.startswith(".") and p.suffix != ".log":
                found.add(p.relative_to(PROJECT_ROOT).as_posix())
    return sorted(found)


def collect_zenodo_extra_rel_paths() -> List[str]:
    globs = [
        "data/tier1_metadata/tier1_fetch_summary.json",
        "data/tier1_metadata/tier1_samples.jsonl",
        "data/tier1_metadata/tier1_samples.tsv",
        "results/primary_tables/PRJEB34168/*.tsv",
        "results/primary_tables/PRJNA642975/*.tsv",
    ]
    found = set()
    for pat in globs:
        for p in PROJECT_ROOT.glob(pat):
            if p.is_file() and not p.name.startswith("."):
                found.add(p.relative_to(PROJECT_ROOT).as_posix())
    return sorted(found)


def _load_checksum_module():
    spec = importlib.util.spec_from_file_location(
        "repro_checksums", str(PROJECT_ROOT / "scripts" / "08_generate_repro_checksums.py")
    )
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def build_zenodo_metadata_json() -> Dict[str, object]:
    return {
        "upload_type": "dataset",
        "publication_date": "2026-12-11",
        "title": (
            "Hidden Sequence-Level Batches and Analytical Multiverse Variability Jointly Govern "
            "Reproducibility in Public 16S rRNA Microbiome Studies: Data, Primary Matrices, "
            "1,440-Specification Multiverse Outputs, and Reproducible Code Archive (v1.0.0)"
        ),
        "doi": ZENODO_DOI,
        "prereserve_doi": {"doi": ZENODO_DOI, "recid": 25087010},
        "creators": [
            {
                "name": "Kato, Sora",
                "affiliation": "Graduate School of Human Sciences, Waseda University, Tokorozawa, Saitama, Japan",
                "orcid": "0009-0006-7824-3266",
            },
            {
                "name": "Nishimura, Shoji",
                "affiliation": "Faculty of Human Sciences, Waseda University, Tokorozawa, Saitama, Japan",
                "orcid": "0000-0001-5975-2002",
            },
        ],
        "description": (
            "Complete reproducible data and code archive supporting 'Hidden Sequence-Level Batches and "
            "Analytical Multiverse Variability Jointly Govern Reproducibility in Public 16S rRNA Microbiome "
            "Studies: A Repository Audit and 1,440-Specification Benchmark'. Includes: (1) Tier 1 deduplicated "
            "8,783-BioSample metadata audit tables across 407 BioProjects, BioProject cluster-sensitivity ledger, "
            "2014-2026 temporal stratification ledgers, and 400-sample native BioSample XML audit ledger; "
            "(2) curated Tier 2 M0/M1/M2 metadata matrices for PRJEB34168 (MS, n=65) and PRJNA642975 (ASD, n=86); "
            "(3) all 48 exported primary genus, raw_genus, ASV, and taxonomy matrices; (4) 1,440 multivariable "
            "differential abundance outputs (ALDEx2, ANCOM-BC2, DESeq2, LinDA, MaAsLin2), 720 PERMANOVA models "
            "(288 main + 432 sensitivity), 336 PERMDISP (betadisper) evaluations, taxon-dropout and REML "
            "singularity diagnostics, and three-block descriptive orthogonal variance decompositions; and "
            "(5) locked conda/micromamba environment files, Google Colab notebooks, unit-tested Python/R/Bash "
            "scripts, synchronized manuscripts, and SHA256 checksum manifests. Re-downloadable third-party raw "
            "FASTQ reads are available from ENA/SRA under accessions PRJEB34168 (ERP117035) and PRJNA642975 (SRP269299)."
        ),
        "access_right": "open",
        "license": "CC-BY-4.0",
        "notes": (
            "Dual-licensed open-science archive: all analysis source code and scripts are released under the "
            "MIT License (see LICENSE), and all curated metadata tables, derived count matrices, statistical "
            "outputs, and figures are released under Creative Commons Attribution 4.0 International (CC-BY-4.0). "
            f"Correspondence: Shoji Nishimura (kickaha@waseda.jp). Companion GitHub repository: {GITHUB_REPO_URL}."
        ),
        "keywords": [
            "16S rRNA amplicon sequencing",
            "microbiome metadata quality",
            "MIxS compliance",
            "hidden batch effects",
            "multiverse analysis",
            "differential abundance analysis",
            "variance partitioning",
            "reproducibility",
        ],
        "related_identifiers": [
            {
                "identifier": GITHUB_REPO_URL,
                "relation": "isSupplementTo",
                "scheme": "url",
                "resource_type": "software",
            },
            {
                "identifier": "https://www.ebi.ac.uk/ena/browser/view/PRJEB34168",
                "relation": "references",
                "scheme": "url",
                "resource_type": "dataset",
            },
            {
                "identifier": "https://www.ebi.ac.uk/ena/browser/view/PRJNA642975",
                "relation": "references",
                "scheme": "url",
                "resource_type": "dataset",
            },
        ],
        "version": "1.0.0",
        "language": "eng",
    }


def write_zenodo_manifest(zn_dir: Path) -> int:
    manifest_path = zn_dir / "MANIFEST.tsv"
    lines = ["relative_path\tsize_bytes\tsha256"]
    files = sorted(
        (p for p in zn_dir.rglob("*") if p.is_file() and p.name != "MANIFEST.tsv"),
        key=lambda p: p.relative_to(zn_dir).as_posix(),
    )
    for f in files:
        rel = f.relative_to(zn_dir).as_posix()
        size = f.stat().st_size
        sha = hashlib.sha256(f.read_bytes()).hexdigest()
        lines.append(f"{rel}\t{size}\t{sha}")
    manifest_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return len(files)


def build_zenodo_tarball(zn_dir: Path, tar_path: Path, sha_path: Path) -> str:
    prefix = "microbiome-multiverse-audit-v1.0.0"
    files = sorted(
        (p for p in zn_dir.rglob("*") if p.is_file()),
        key=lambda p: p.relative_to(zn_dir).as_posix(),
    )
    with tarfile.open(tar_path, "w:gz", compresslevel=6) as tf:
        for f in files:
            arcname = f"{prefix}/{f.relative_to(zn_dir).as_posix()}"
            tf.add(f, arcname=arcname, recursive=False)
    digest = hashlib.sha256(tar_path.read_bytes()).hexdigest()
    sha_path.write_text(f"{digest}  {tar_path.name}\n", encoding="utf-8")
    return digest


def main() -> None:
    if STAGING_ROOT.exists():
        shutil.rmtree(STAGING_ROOT)
    GITHUB_DIR.mkdir(parents=True, exist_ok=True)
    ZENODO_DIR.mkdir(parents=True, exist_ok=True)

    gh_files = collect_github_rel_paths()
    zn_extra = collect_zenodo_extra_rel_paths()
    chk_mod = _load_checksum_module()

    # 1. Populate GitHub Clean Repository Copy
    for rel in gh_files:
        _copy_rel(rel, GITHUB_DIR)
    (GITHUB_DIR / "LICENSE").write_text(MIT_LICENSE_TEXT, encoding="utf-8")
    (GITHUB_DIR / ".gitignore").write_text(GITIGNORE_TEXT, encoding="utf-8")
    n_gh_chk = chk_mod.generate_checksums(GITHUB_DIR, GITHUB_DIR / "CHECKSUMS.sha256")

    # 2. Populate Zenodo Archival Bundle (GitHub base + Tier 1 tables + 48 primary matrices)
    for rel in gh_files:
        _copy_rel(rel, ZENODO_DIR)
    for rel in zn_extra:
        _copy_rel(rel, ZENODO_DIR)
    (ZENODO_DIR / "LICENSE").write_text(MIT_LICENSE_TEXT, encoding="utf-8")
    (ZENODO_DIR / ".gitignore").write_text(GITIGNORE_TEXT, encoding="utf-8")
    (ZENODO_DIR / "ZENODO_METADATA.json").write_text(
        json.dumps(build_zenodo_metadata_json(), indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    # Generate comprehensive CHECKSUMS.sha256 for Zenodo bundle (including Tier 1 & primary matrices)
    zn_all_for_chk = sorted(
        p
        for p in ZENODO_DIR.rglob("*")
        if p.is_file() and p.name not in {"CHECKSUMS.sha256", "MANIFEST.tsv"}
    )
    chk_lines = [
        f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(ZENODO_DIR).as_posix()}"
        for p in zn_all_for_chk
    ]
    (ZENODO_DIR / "CHECKSUMS.sha256").write_text("\n".join(chk_lines) + "\n", encoding="utf-8")
    n_manifest = write_zenodo_manifest(ZENODO_DIR)

    # 3. Package compressed Zenodo tarball + SHA256
    tar_sha = build_zenodo_tarball(ZENODO_DIR, ZENODO_TAR, ZENODO_TAR_SHA)

    gh_all = [p for p in GITHUB_DIR.rglob("*") if p.is_file()]
    gh_total_mb = sum(p.stat().st_size for p in gh_all) / (1024 * 1024)
    gh_largest = max(gh_all, key=lambda p: p.stat().st_size)
    zn_all = [p for p in ZENODO_DIR.rglob("*") if p.is_file()]
    zn_total_mb = sum(p.stat().st_size for p in zn_all) / (1024 * 1024)
    tar_mb = ZENODO_TAR.stat().st_size / (1024 * 1024)

    print(
        f"[GITHUB CLEAN]  {len(gh_all)} files | {gh_total_mb:.2f} MB total | "
        f"max={gh_largest.relative_to(GITHUB_DIR)} ({gh_largest.stat().st_size / (1024*1024):.2f} MB) | "
        f"checksums={n_gh_chk}"
    )
    print(
        f"[ZENODO BUNDLE] {len(zn_all)} files | {zn_total_mb:.2f} MB uncompressed | "
        f"MANIFEST.tsv={n_manifest} rows"
    )
    print(f"[ZENODO TAR.GZ] {tar_mb:.2f} MB | SHA256={tar_sha}")


if __name__ == "__main__":
    main()
