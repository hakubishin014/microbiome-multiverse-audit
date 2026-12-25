#!/usr/bin/env python3
"""Export completed QIIME 2 Multiverse artifacts into lightweight Colab-ready TSVs.

For every completed condition in `data/qiime2_work/`:
1. Extracts `feature-table.biom` -> TSV (via `biom convert` inside `qiime2-2026.10`)
   and `taxonomy.tsv` directly from `.qza` archives.
2. Harmonizes taxonomy strings across SILVA 138.2, SILVA 138, Greengenes2 2024.09,
   and Greengenes 13_8 into canonical Genus keys (`canonical_genus`) so cross-DB
   Jaccard similarity, Spearman correlation, and Sign-Flip analyses are apples-to-apples.
3. Writes lightweight Genus count matrices, ASV/OTU count matrices, taxonomy tables,
   and `results/primary_tables/multiverse_index.csv` for Google Drive -> Colab sync.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import re
import subprocess
import sys
import tempfile
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
DEFAULT_MAMBA_ROOT = Path.home() / ".bioinfo_mamba"
DEFAULT_WORK_DIR = PROJECT_ROOT / "data" / "qiime2_work"
DEFAULT_OUT_DIR = PROJECT_ROOT / "results" / "primary_tables"
DEFAULT_META_DIR = PROJECT_ROOT / "data" / "tier2_metadata"
DEFAULT_LOG_JSONL = (
    PROJECT_ROOT / "results" / "resource_logs" / "multiverse_resource_log.jsonl"
)

RANK_PREFIX_RE = re.compile(r"^[dkpcofgs]__")
# Strip Greengenes2 / GTDB polyphyletic letter & numeric clade suffixes, e.g.:
# Bacteroides_H_857956 -> Bacteroides, Phocaeicola_A -> Phocaeicola, Agathobacter_164117 -> Agathobacter
GG2_CLADE_SUFFIX_RE = re.compile(r"(?:_[A-Z])?(?:_\d+)?$")


def _load_runner_module():
    path = PROJECT_ROOT / "scripts" / "04_run_multiverse_m4.py"
    spec = importlib.util.spec_from_file_location("run_multiverse_m4", str(path))
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["run_multiverse_m4"] = mod
    spec.loader.exec_module(mod)
    return mod


def _clean_canonical_taxon(name: str, strip_gg2_suffix: bool = False) -> str:
    """Normalize brackets (e.g. [Ruminococcus]), whitespace, and optional GG2 clade suffixes."""
    cleaned = name.strip().replace("[", "").replace("]", "")
    cleaned = re.sub(r"\s+", "_", cleaned)
    if strip_gg2_suffix:
        stripped = GG2_CLADE_SUFFIX_RE.sub("", cleaned)
        if stripped:
            cleaned = stripped
    return cleaned


def parse_taxonomy_to_genus(taxon_str: str) -> Dict[str, str]:
    """Parse SILVA, Greengenes2, or Greengenes 13_8 taxonomy strings to Genus level."""
    raw = (taxon_str or "").strip()
    if not raw or raw.lower().startswith("unassigned"):
        return {
            "phylum": "Unassigned",
            "genus": "Unassigned",
            "canonical_genus": "Unassigned",
            "raw_taxonomy": raw or "Unassigned",
        }

    parts = [p.strip() for p in raw.split(";") if p.strip()]
    ranks: Dict[str, str] = {}
    last_named_rank = ""
    last_named_val = ""

    for part in parts:
        match = re.match(r"^([dkpcofgs])__(.*)$", part)
        if match:
            rank_code = match.group(1)
            val = match.group(2).strip()
            if val and val.lower() not in {"uncultured", "unidentified", "metagenome"}:
                ranks[rank_code] = val
                if rank_code != "s":
                    last_named_rank = rank_code
                    last_named_val = val
        else:
            # Handle rare unprefixed single-token assignments (e.g. "Bacteria")
            if part.lower() not in {"uncultured", "unidentified"}:
                last_named_rank = "d"
                last_named_val = part

    phylum = ranks.get("p", "Unclassified")
    genus = ranks.get("g", "")

    if genus:
        canonical = _clean_canonical_taxon(genus, strip_gg2_suffix=True)
        raw_genus = genus.strip()
    elif last_named_val:
        canonical = f"Unclassified_{last_named_rank}__{_clean_canonical_taxon(last_named_val, strip_gg2_suffix=True)}"
        raw_genus = f"Unclassified_{last_named_rank}__{last_named_val.strip()}"
    else:
        canonical = "Unassigned"
        raw_genus = "Unassigned"

    return {
        "phylum": phylum,
        "genus": raw_genus,
        "canonical_genus": canonical,
        "raw_taxonomy": raw,
    }


def extract_qza_member(qza_path: Path, suffix: str, dest_path: Path) -> Path:
    """Extract a member file (e.g., 'feature-table.biom' or 'taxonomy.tsv') from a .qza."""
    with zipfile.ZipFile(qza_path, "r") as zf:
        matches = [n for n in zf.namelist() if n.endswith(f"/data/{suffix}")]
        if not matches:
            raise FileNotFoundError(f"No data/{suffix} inside {qza_path}")
        dest_path.parent.mkdir(parents=True, exist_ok=True)
        with zf.open(matches[0]) as src, dest_path.open("wb") as dst:
            dst.write(src.read())
    return dest_path


def convert_biom_to_tsv(
    biom_path: Path, tsv_path: Path, mamba_root: Path = DEFAULT_MAMBA_ROOT
) -> Path:
    """Convert HDF5 BIOM v2.1 table to TSV using biom-format inside qiime2-2026.10."""
    env = os.environ.copy()
    env["MAMBA_ROOT_PREFIX"] = str(mamba_root)
    cmd = [
        "micromamba",
        "run",
        "-n",
        "qiime2-2026.10",
        "biom",
        "convert",
        "-i",
        str(biom_path),
        "-o",
        str(tsv_path),
        "--to-tsv",
    ]
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"biom convert failed on {biom_path}:\n{proc.stderr.strip()}"
        )
    return tsv_path


def _read_feature_table_tsv(ft_tsv: Path) -> Tuple[List[str], Dict[str, List[int]]]:
    """Read a BIOM-exported TSV (skipping '# Constructed from biom file' header)."""
    lines = ft_tsv.read_text(encoding="utf-8").splitlines()
    header_idx = 0
    for i, line in enumerate(lines):
        if line.startswith("#OTU ID\t") or line.startswith("feature-id\t"):
            header_idx = i
            break
    header = lines[header_idx].split("\t")
    sample_ids = header[1:]
    feature_counts: Dict[str, List[int]] = {}
    for line in lines[header_idx + 1 :]:
        if not line.strip():
            continue
        cols = line.split("\t")
        fid = cols[0]
        counts = [int(round(float(x))) for x in cols[1 : 1 + len(sample_ids)]]
        feature_counts[fid] = counts
    return sample_ids, feature_counts


def collapse_to_genus_tsv(
    feature_table_tsv: Path,
    taxonomy_tsv: Path,
    out_genus_tsv: Path,
    out_raw_genus_tsv: Optional[Path] = None,
) -> Dict[str, int]:
    """Collapse feature-level count TSV + taxonomy TSV to canonical (and optional raw) Genus count matrices."""
    sample_ids, feature_counts = _read_feature_table_tsv(feature_table_tsv)

    tax_map: Dict[str, Dict[str, str]] = {}
    with taxonomy_tsv.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            fid = row.get("Feature ID") or row.get("feature-id") or ""
            taxon = row.get("Taxon") or row.get("taxon") or "Unassigned"
            tax_map[fid] = parse_taxonomy_to_genus(taxon)

    genus_totals: Dict[str, List[int]] = defaultdict(lambda: [0] * len(sample_ids))
    genus_phylum: Dict[str, str] = {}
    raw_genus_totals: Dict[str, List[int]] = defaultdict(lambda: [0] * len(sample_ids))
    raw_genus_phylum: Dict[str, str] = {}
    total_reads = 0
    unassigned_reads = 0
    sample_totals = [0] * len(sample_ids)

    for fid, counts in feature_counts.items():
        parsed = tax_map.get(
            fid,
            {
                "phylum": "Unassigned",
                "genus": "Unassigned",
                "canonical_genus": "Unassigned",
                "raw_taxonomy": "Unassigned",
            },
        )
        gkey = parsed["canonical_genus"]
        rkey = parsed["genus"]
        if gkey not in genus_phylum:
            genus_phylum[gkey] = parsed["phylum"]
        if rkey not in raw_genus_phylum:
            raw_genus_phylum[rkey] = parsed["phylum"]
        agg = genus_totals[gkey]
        ragg = raw_genus_totals[rkey]
        for idx, val in enumerate(counts):
            agg[idx] += val
            ragg[idx] += val
            sample_totals[idx] += val
            total_reads += val
            if gkey == "Unassigned" or gkey.startswith("Unclassified_"):
                unassigned_reads += val

    out_genus_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_genus_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["canonical_genus", "phylum"] + sample_ids)
        for gkey in sorted(genus_totals.keys()):
            writer.writerow([gkey, genus_phylum[gkey]] + genus_totals[gkey])

    if out_raw_genus_tsv is not None:
        out_raw_genus_tsv.parent.mkdir(parents=True, exist_ok=True)
        with out_raw_genus_tsv.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(["raw_genus", "phylum"] + sample_ids)
            for rkey in sorted(raw_genus_totals.keys()):
                writer.writerow([rkey, raw_genus_phylum[rkey]] + raw_genus_totals[rkey])

    non_empty_samples = sum(1 for x in sample_totals if x > 0)
    return {
        "n_samples": len(sample_ids),
        "n_non_empty_samples": non_empty_samples,
        "n_features": len(feature_counts),
        "n_genera": len(genus_totals),
        "n_raw_genera": len(raw_genus_totals),
        "total_reads": total_reads,
        "unclassified_or_unassigned_reads": unassigned_reads,
        "median_reads_per_sample": int(
            sorted(sample_totals)[len(sample_totals) // 2]
        )
        if sample_totals
        else 0,
    }


def _load_resource_peaks(log_jsonl: Path) -> Dict[str, Dict[str, Optional[float]]]:
    """Load latest elapsed_sec and peak_rss_mb per step from JSONL log."""
    peaks: Dict[str, Dict[str, Optional[float]]] = {}
    if not log_jsonl.exists():
        return peaks
    for line in log_jsonl.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        peaks[rec["step"]] = {
            "elapsed_sec": rec.get("elapsed_sec"),
            "peak_rss_mb": rec.get("peak_rss_mb"),
        }
    return peaks


def export_all_completed(
    work_dir: Path = DEFAULT_WORK_DIR,
    out_dir: Path = DEFAULT_OUT_DIR,
    meta_dir: Path = DEFAULT_META_DIR,
    log_jsonl: Path = DEFAULT_LOG_JSONL,
    mamba_root: Path = DEFAULT_MAMBA_ROOT,
    bioprojects: Sequence[str] = ("PRJEB34168", "PRJNA642975"),
) -> List[Dict]:
    """Export all completed Multiverse conditions into Colab-ready TSVs + master index."""
    runner = _load_runner_module()
    resource_peaks = _load_resource_peaks(log_jsonl)
    index_rows: List[Dict] = []

    for bp in bioprojects:
        m1_path = meta_dir / bp / "metadata_M1_normalized.tsv"
        expected_ids = set()
        if m1_path.exists():
            with m1_path.open("r", encoding="utf-8") as fh:
                expected_ids = {r["sample-id"] for r in csv.DictReader(fh, delimiter="\t")}

        bp_out = out_dir / bp
        bp_out.mkdir(parents=True, exist_ok=True)

        for cond in runner.build_multiverse_conditions(bp):
            stage_dir = (
                work_dir / bp / cond.env_tag / f"{cond.qc_profile}__{cond.denoiser}"
            )
            table_qza = stage_dir / "table.qza"
            tax_qza = (
                work_dir
                / bp
                / "taxonomy"
                / f"{cond.condition_id}_{cond.env_tag}_{cond.qc_profile}_{cond.denoiser}_{cond.reference_db}_tax.qza"
            )
            if not (table_qza.exists() and tax_qza.exists()):
                continue

            prefix = f"{cond.condition_id}_{cond.env_tag}_{cond.qc_profile}_{cond.denoiser}_{cond.reference_db}"
            asv_tsv = bp_out / f"{prefix}_asv_counts.tsv"
            tax_tsv = bp_out / f"{prefix}_taxonomy.tsv"
            genus_tsv = bp_out / f"{prefix}_genus_counts.tsv"
            raw_genus_tsv = bp_out / f"{prefix}_raw_genus_counts.tsv"

            with tempfile.TemporaryDirectory() as td:
                biom_tmp = Path(td) / "feature-table.biom"
                extract_qza_member(table_qza, "feature-table.biom", biom_tmp)
                convert_biom_to_tsv(biom_tmp, asv_tsv, mamba_root=mamba_root)
            extract_qza_member(tax_qza, "taxonomy.tsv", tax_tsv)
            stats = collapse_to_genus_tsv(
                asv_tsv, tax_tsv, genus_tsv, out_raw_genus_tsv=raw_genus_tsv
            )

            sample_ids, _ = _read_feature_table_tsv(asv_tsv)
            metadata_overlap = (
                len(set(sample_ids) & expected_ids) if expected_ids else len(sample_ids)
            )
            clf_step = f"{bp}_{cond.condition_id}_classify_{cond.reference_db}"
            clf_perf = resource_peaks.get(clf_step, {})

            index_rows.append(
                {
                    "bioproject": bp,
                    "condition_id": cond.condition_id,
                    "design_block": cond.design_block,
                    "qiime_env": cond.qiime_env,
                    "env_tag": cond.env_tag,
                    "qc_profile": cond.qc_profile,
                    "denoiser": cond.denoiser,
                    "reference_db": cond.reference_db,
                    "n_samples_exported": stats["n_samples"],
                    "n_non_empty_samples": stats["n_non_empty_samples"],
                    "n_metadata_matched": metadata_overlap,
                    "n_features": stats["n_features"],
                    "n_genera": stats["n_genera"],
                    "total_reads": stats["total_reads"],
                    "median_reads_per_sample": stats["median_reads_per_sample"],
                    "unclassified_pct": round(
                        100.0
                        * stats["unclassified_or_unassigned_reads"]
                        / max(stats["total_reads"], 1),
                        2,
                    ),
                    "classify_elapsed_sec": clf_perf.get("elapsed_sec", ""),
                    "classify_peak_rss_mb": clf_perf.get("peak_rss_mb", ""),
                    "genus_tsv": str(genus_tsv.relative_to(PROJECT_ROOT)),
                    "asv_tsv": str(asv_tsv.relative_to(PROJECT_ROOT)),
                    "taxonomy_tsv": str(tax_tsv.relative_to(PROJECT_ROOT)),
                }
            )

    index_csv = out_dir / "multiverse_index.csv"
    out_dir.mkdir(parents=True, exist_ok=True)
    if index_rows:
        with index_csv.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(index_rows[0].keys()))
            writer.writeheader()
            writer.writerows(index_rows)
    print(f"[EXPORT] Exported {len(index_rows)} completed conditions -> {index_csv}")
    return index_rows


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Export completed QIIME 2 Multiverse .qza outputs to Colab-ready TSVs."
    )
    parser.add_argument(
        "--bioprojects",
        nargs="+",
        default=["PRJEB34168", "PRJNA642975"],
        choices=["PRJEB34168", "PRJNA642975"],
    )
    parser.add_argument("--work-dir", type=Path, default=DEFAULT_WORK_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args(argv)

    export_all_completed(
        work_dir=args.work_dir,
        out_dir=args.out_dir,
        bioprojects=args.bioprojects,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
