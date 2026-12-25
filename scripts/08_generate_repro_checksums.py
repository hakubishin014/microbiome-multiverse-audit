#!/usr/bin/env python3
"""Generate deterministic SHA256 checksum ledger (`CHECKSUMS.sha256`) for Zenodo/GitHub archival."""

from __future__ import annotations

import hashlib
import os
from pathlib import Path
from typing import List

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))

TRACKED_GLOBS = [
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
    "manuscript/*.md",
    "manuscript/submissions/*/*.md",
    "manuscript/submissions/*/*.zip",
    "manuscript/submissions/gigascience_oup/main_compiled.pdf",
    "manuscript/submissions/preprint_biorxiv/preprint.tex",
    "manuscript/submissions/preprint_biorxiv/preprint_biorxiv.pdf",
    "Template_for_GigaScience_Journal_Manuscript_Submissions/main.tex",
    "Template_for_GigaScience_Journal_Manuscript_Submissions/preprint.tex",
    "Template_for_GigaScience_Journal_Manuscript_Submissions/paper-refs.bib",
    "Template_for_GigaScience_Journal_Manuscript_Submissions/oup-contemporary.cls",
    "Template_for_GigaScience_Journal_Manuscript_Submissions/vancouver-authoryear.bst",
    "Template_for_GigaScience_Journal_Manuscript_Submissions/figures_preview/*.jpg",
    "notebooks_colab/*.ipynb",
    "results/tier1_*.json",
    "results/tier1_*.csv",
    "results/reference_doi_audit.json",
    "results/primary_tables/multiverse_index.csv",
    "results/multiverse_daa/daa_run_summary.json",
    "results/multiverse_daa/multiverse_metrics_summary.json",
    "results/multiverse_daa/variance_partitioning.csv",
    "results/multiverse_daa/variance_partitioning_blocks.csv",
    "results/multiverse_daa/variance_partitioning_interactions.csv",
    "results/multiverse_daa/betadisper_all_results.csv",
    "results/multiverse_daa/taxon_dropout_audit.csv",
    "results/multiverse_daa/reml_singularity_diagnostic.json",
    "results/multiverse_daa/pairwise_concordance.csv",
    "results/multiverse_daa/sign_flip_genera.csv",
    "results/multiverse_daa/permanova_all_results.csv",
    "results/multiverse_daa/daa_all_results.tsv.gz",
    "results/multiverse_daa/m0_wilcoxon_clr_reference.tsv.gz",
    "results/sensitivity_experiments/sensitivity_*.json",
    "results/sensitivity_experiments/sensitivity_*.csv",
    "results/resource_logs/qiime2_env_versions.txt",
    "results/resource_logs/daa_env_versions.txt",
    "results/resource_logs/tier2_download_log.json",
    "results/resource_logs/multiverse_resource_log.jsonl",
    "results/figures/fig*.png",
    "results/figures/fig*.pdf",
]


def collect_tracked_files(root: Path = PROJECT_ROOT) -> List[Path]:
    found = set()
    for pattern in TRACKED_GLOBS:
        for p in root.glob(pattern):
            if p.is_file():
                found.add(p)
    return sorted(found, key=lambda p: str(p.relative_to(root)))


def generate_checksums(root: Path = PROJECT_ROOT, out_file: Path = PROJECT_ROOT / "CHECKSUMS.sha256") -> int:
    files = collect_tracked_files(root)
    lines = []
    for f in files:
        digest = hashlib.sha256(f.read_bytes()).hexdigest()
        rel = f.relative_to(root).as_posix()
        lines.append(f"{digest}  {rel}")
    out_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[CHECKSUMS] Wrote {len(lines)} SHA256 entries -> {out_file}")
    return len(lines)


if __name__ == "__main__":
    generate_checksums()
