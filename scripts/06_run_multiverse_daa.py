#!/usr/bin/env python3
"""Checkpointed orchestrator for Secondary Multiverse DAA (1,440 runs) & PERMANOVA (288 models).

Iterates over all 48 exported primary Genus tables (24 conditions x 2 BioProjects)
x 3 Metadata conditions (M0_unadjusted, M1_normalized, M2_adjusted) = 144 R engine
invocations, each executing:
- 2 PERMANOVA models (Bray-Curtis + Aitchison, 999 permutations) -> 288 models total.
- 5 multivariable DAA methods (ALDEx2, ANCOM-BC2, DESeq2, LinDA, MaAsLin2) x 2 prevalence
  thresholds (5%, 10%) -> 1,440 Multiverse DAA evaluations total.

Merges all per-unit cached outputs into:
- `results/multiverse_daa/daa_all_results.tsv.gz`
- `results/multiverse_daa/permanova_all_results.csv`
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
DEFAULT_MAMBA_ROOT = Path.home() / ".bioinfo_mamba"
DEFAULT_INDEX_CSV = PROJECT_ROOT / "results" / "primary_tables" / "multiverse_index.csv"
DEFAULT_META_DIR = PROJECT_ROOT / "data" / "tier2_metadata"
DEFAULT_OUT_DIR = PROJECT_ROOT / "results" / "multiverse_daa"
R_ENGINE = PROJECT_ROOT / "scripts" / "06b_daa_methods.R"

DAA_METHODS = ("ALDEx2", "ANCOM-BC2", "DESeq2", "LinDA", "MaAsLin2")
METADATA_CONDITIONS = ("M0_unadjusted", "M1_normalized", "M2_adjusted")
PREVALENCE_THRESHOLDS = (0.05, 0.10)


@dataclass(frozen=True)
class UnitJob:
    """One (primary_condition, metadata_condition) unit covering 5 DAA x 2 prev + 2 PERMANOVA."""

    job_id: str
    bioproject: str
    condition_id: str
    design_block: str
    env_tag: str
    qc_profile: str
    denoiser: str
    reference_db: str
    metadata_condition: str
    genus_tsv: str


def build_permanova_specs(index_csv: Path = DEFAULT_INDEX_CSV) -> List[UnitJob]:
    """Return 144 (48 primary tables x 3 metadata) unit jobs (288 PERMANOVA models)."""
    with index_csv.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    jobs: List[UnitJob] = []
    for r in rows:
        for mcond in METADATA_CONDITIONS:
            jobs.append(
                UnitJob(
                    job_id=f"{r['bioproject']}_{r['condition_id']}_{mcond}",
                    bioproject=r["bioproject"],
                    condition_id=r["condition_id"],
                    design_block=r["design_block"],
                    env_tag=r["env_tag"],
                    qc_profile=r["qc_profile"],
                    denoiser=r["denoiser"],
                    reference_db=r["reference_db"],
                    metadata_condition=mcond,
                    genus_tsv=r["genus_tsv"],
                )
            )
    return jobs


def build_daa_specs(index_csv: Path = DEFAULT_INDEX_CSV) -> List[Dict]:
    """Return 288 (table x metadata x prevalence) DAA specs (x 5 methods = 1,440 runs)."""
    units = build_permanova_specs(index_csv)
    specs: List[Dict] = []
    for u in units:
        for prev in PREVALENCE_THRESHOLDS:
            specs.append(
                {
                    "job_id": f"{u.job_id}_prev{int(round(prev * 100))}",
                    "bioproject": u.bioproject,
                    "condition_id": u.condition_id,
                    "metadata_condition": u.metadata_condition,
                    "prevalence": prev,
                    "genus_tsv": u.genus_tsv,
                }
            )
    return specs


def prepare_metadata_frame(
    bioproject: str,
    metadata_condition: str,
    meta_dir: Path = DEFAULT_META_DIR,
) -> Dict:
    """Prepare aligned metadata rows and covariate list for (bioproject, M0/M1/M2)."""
    if bioproject == "PRJEB34168":
        src = meta_dir / "PRJEB34168" / "metadata_M2_confounder_adjusted.tsv"
        with src.open("r", encoding="utf-8") as fh:
            all_rows = list(csv.DictReader(fh, delimiter="\t"))
        if metadata_condition == "M0_unadjusted":
            rows = all_rows
            covs: List[str] = []
        elif metadata_condition == "M1_normalized":
            # Harmonized core demographic adjustment (full n=65; age & sex 100% complete)
            rows = all_rows
            covs = ["host_age", "host_sex"]
        elif metadata_condition == "M2_adjusted":
            rows = all_rows
            covs = ["host_age", "host_sex", "host_bmi_imputed", "collection_year"]
        else:
            raise ValueError(f"Unknown metadata condition: {metadata_condition}")

    elif bioproject == "PRJNA642975":
        src = meta_dir / "PRJNA642975" / "metadata_M2_with_seqbatch.tsv"
        if not src.exists():
            src = meta_dir / "PRJNA642975" / "metadata_M2_confounder_adjusted.tsv"
        with src.open("r", encoding="utf-8") as fh:
            all_rows = list(csv.DictReader(fh, delimiter="\t"))
        if metadata_condition == "M0_unadjusted":
            rows = all_rows
            covs = []
        elif metadata_condition == "M1_normalized":
            rows = all_rows
            covs = ["host_age", "host_sex"]
        elif metadata_condition == "M2_adjusted":
            rows = all_rows
            covs = ["host_age", "host_sex", "fastq_read_len_batch", "collection_year"]
        else:
            raise ValueError(f"Unknown metadata condition: {metadata_condition}")
    else:
        raise ValueError(f"Unsupported BioProject: {bioproject}")

    prepared_rows: List[Dict[str, str]] = []
    for r in rows:
        item = {
            "sample_id": r["sample-id"],
            "case_binary": str(r["case_binary"]),
            "disease_group": r["disease_group"],
        }
        for c in covs:
            item[c] = str(r.get(c, ""))
        prepared_rows.append(item)

    return {
        "bioproject": bioproject,
        "metadata_condition": metadata_condition,
        "covariates": covs,
        "rows": prepared_rows,
    }


def filter_by_prevalence(
    taxon_counts: Dict[str, Sequence[int]], min_prevalence: float = 0.10
) -> Dict[str, List[int]]:
    """Filter taxon->counts mapping by sample prevalence and drop Unassigned."""
    kept: Dict[str, List[int]] = {}
    for taxon, vals in taxon_counts.items():
        if taxon == "Unassigned" or not vals:
            continue
        prev = sum(1 for v in vals if v > 0) / float(len(vals))
        if prev >= min_prevalence:
            kept[taxon] = list(vals)
    return kept


def run_single_unit(
    job: UnitJob,
    cache_dir: Path,
    meta_dir: Path = DEFAULT_META_DIR,
    mamba_root: Path = DEFAULT_MAMBA_ROOT,
    prevalences: Sequence[float] = PREVALENCE_THRESHOLDS,
) -> Dict:
    """Execute 06b_daa_methods.R for one (table, metadata) unit with caching."""
    out_daa = cache_dir / f"{job.job_id}_daa.tsv"
    out_perm = cache_dir / f"{job.job_id}_perm.tsv"
    if (
        out_daa.exists()
        and out_daa.stat().st_size > 0
        and out_perm.exists()
        and out_perm.stat().st_size > 0
    ):
        return {"job_id": job.job_id, "status": "cached", "elapsed_sec": 0.0}

    meta_pkg = prepare_metadata_frame(job.bioproject, job.metadata_condition, meta_dir)
    genus_path = PROJECT_ROOT / job.genus_tsv
    if not genus_path.exists():
        raise FileNotFoundError(f"Missing genus TSV: {genus_path}")

    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".tsv", delete=False, encoding="utf-8", newline=""
    ) as tf:
        fields = list(meta_pkg["rows"][0].keys())
        writer = csv.DictWriter(tf, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(meta_pkg["rows"])
        meta_tmp = Path(tf.name)

    try:
        env = os.environ.copy()
        env["MAMBA_ROOT_PREFIX"] = str(mamba_root)
        cmd = [
            "micromamba",
            "run",
            "-n",
            "daa-stats",
            "Rscript",
            str(R_ENGINE),
            "--genus-tsv",
            str(genus_path),
            "--meta-tsv",
            str(meta_tmp),
            "--covariates",
            ",".join(meta_pkg["covariates"]),
            "--prevalences",
            ",".join(f"{p:.2f}" for p in prevalences),
            "--out-daa",
            str(out_daa),
            "--out-perm",
            str(out_perm),
        ]
        t0 = time.monotonic()
        proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
        elapsed = round(time.monotonic() - t0, 2)
        if proc.returncode != 0:
            raise RuntimeError(
                f"R engine failed for {job.job_id} (rc={proc.returncode}):\n"
                f"{proc.stderr[-1500:]}"
            )
        return {"job_id": job.job_id, "status": "ok", "elapsed_sec": elapsed}
    finally:
        meta_tmp.unlink(missing_ok=True)


def merge_cached_outputs(jobs: Sequence[UnitJob], cache_dir: Path, out_dir: Path) -> Dict:
    """Merge all completed per-unit TSVs into consolidated DAA and PERMANOVA datasets."""
    out_dir.mkdir(parents=True, exist_ok=True)
    daa_gz = out_dir / "daa_all_results.tsv.gz"
    perm_csv = out_dir / "permanova_all_results.csv"

    daa_fields = [
        "spec_id",
        "bioproject",
        "condition_id",
        "design_block",
        "env_tag",
        "qc_profile",
        "denoiser",
        "reference_db",
        "metadata_condition",
        "prevalence",
        "daa_method",
        "genus",
        "lfc",
        "se",
        "stat",
        "p_value",
        "q_value",
        "converged",
    ]
    perm_fields = [
        "bioproject",
        "condition_id",
        "design_block",
        "env_tag",
        "qc_profile",
        "denoiser",
        "reference_db",
        "metadata_condition",
        "distance",
        "term",
        "df",
        "sum_of_sqs",
        "r2",
        "f_stat",
        "p_value",
        "n_samples",
        "formula",
    ]

    daa_rows = 0
    perm_rows = 0
    specs_seen = set()
    converged_specs = set()

    with gzip.open(daa_gz, "wt", encoding="utf-8", newline="") as dfh, perm_csv.open(
        "w", encoding="utf-8", newline=""
    ) as pfh:
        dw = csv.DictWriter(dfh, fieldnames=daa_fields, delimiter="\t")
        dw.writeheader()
        pw = csv.DictWriter(pfh, fieldnames=perm_fields)
        pw.writeheader()

        for job in jobs:
            daa_f = cache_dir / f"{job.job_id}_daa.tsv"
            perm_f = cache_dir / f"{job.job_id}_perm.tsv"
            if daa_f.exists():
                with daa_f.open("r", encoding="utf-8") as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        prev_tag = f"p{int(round(float(r['prevalence']) * 100)):02d}"
                        spec_id = f"{job.bioproject}__{job.condition_id}__{job.metadata_condition}__{prev_tag}__{r['method']}"
                        specs_seen.add(spec_id)
                        if str(r.get("converged", "")).upper() == "TRUE":
                            converged_specs.add(spec_id)
                        dw.writerow(
                            {
                                "spec_id": spec_id,
                                "bioproject": job.bioproject,
                                "condition_id": job.condition_id,
                                "design_block": job.design_block,
                                "env_tag": job.env_tag,
                                "qc_profile": job.qc_profile,
                                "denoiser": job.denoiser,
                                "reference_db": job.reference_db,
                                "metadata_condition": job.metadata_condition,
                                "prevalence": r["prevalence"],
                                "daa_method": r["method"],
                                "genus": r["genus"],
                                "lfc": r["lfc"],
                                "se": r["se"],
                                "stat": r["stat"],
                                "p_value": r["p_value"],
                                "q_value": r["q_value"],
                                "converged": r["converged"],
                            }
                        )
                        daa_rows += 1
            if perm_f.exists():
                with perm_f.open("r", encoding="utf-8") as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        pw.writerow(
                            {
                                "bioproject": job.bioproject,
                                "condition_id": job.condition_id,
                                "design_block": job.design_block,
                                "env_tag": job.env_tag,
                                "qc_profile": job.qc_profile,
                                "denoiser": job.denoiser,
                                "reference_db": job.reference_db,
                                "metadata_condition": job.metadata_condition,
                                "distance": r["distance"],
                                "term": r["term"],
                                "df": r["Df"],
                                "sum_of_sqs": r["SumOfSqs"],
                                "r2": r["R2"],
                                "f_stat": r["f_stat"],
                                "p_value": r["p_value"],
                                "n_samples": r["n_samples"],
                                "formula": r["formula"],
                            }
                        )
                        perm_rows += 1

    summary = {
        "n_unit_jobs": len(jobs),
        "n_daa_specifications": len(specs_seen),
        "n_converged_specifications": len(converged_specs),
        "total_daa_taxon_rows": daa_rows,
        "total_permanova_rows": perm_rows,
        "daa_output": str(daa_gz),
        "permanova_output": str(perm_csv),
    }
    (out_dir / "daa_run_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    return summary


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run 1,440 Multiverse DAA specifications + 288 PERMANOVA models."
    )
    parser.add_argument("--index-csv", type=Path, default=DEFAULT_INDEX_CSV)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--bioprojects", nargs="+", default=None)
    parser.add_argument("--conditions", nargs="+", default=None)
    parser.add_argument("--workers", type=int, default=4, help="Parallel single-threaded R workers (cap 4 for M4 RAM)")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    jobs = build_permanova_specs(args.index_csv)
    if args.bioprojects:
        wanted_bp = set(args.bioprojects)
        jobs = [j for j in jobs if j.bioproject in wanted_bp]
    if args.conditions:
        wanted_c = set(args.conditions)
        jobs = [j for j in jobs if j.condition_id in wanted_c]

    if args.dry_run:
        print(
            f"[DRY-RUN] {len(jobs)} unit jobs -> "
            f"{len(jobs) * len(PREVALENCE_THRESHOLDS) * len(DAA_METHODS)} DAA specs, "
            f"{len(jobs) * 2} PERMANOVA models."
        )
        return 0

    cache_dir = args.out_dir / "unit_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    workers = max(1, min(args.workers, 4))
    t0 = time.monotonic()
    completed = 0
    cached = 0
    print(f"[DAA] Starting {len(jobs)} unit jobs with {workers} worker(s)...", flush=True)

    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(run_single_unit, j, cache_dir): j for j in jobs}
        for fut in as_completed(futs):
            res = fut.result()
            completed += 1
            if res["status"] == "cached":
                cached += 1
            if completed % 10 == 0 or completed == len(jobs):
                elapsed = round(time.monotonic() - t0, 1)
                print(
                    f"  [DAA] {completed}/{len(jobs)} units done "
                    f"(cached={cached}, elapsed={elapsed}s, last={res['job_id']} {res['elapsed_sec']}s)",
                    flush=True,
                )

    summary = merge_cached_outputs(jobs, cache_dir, args.out_dir)
    print(json.dumps(summary, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
