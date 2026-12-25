#!/usr/bin/env python3
"""Serial M4 Mac Multiverse 16S rRNA primary analysis runner (Experiment 4).

Executes the structured 24-condition Multiverse matrix per Tier 2 BioProject
(PRJEB34168 and PRJNA642975 -> 48 conditions total) under strict M4 14 GB RAM
guardrails:
- Strict serial execution (no concurrent DADA2 or Naive Bayes jobs).
- DADA2 capped at --p-n-threads 4.
- Deblur capped at --p-jobs-to-start 2.
- VSEARCH capped at --p-threads 4.
- Naive Bayes classify-sklearn capped at --p-n-jobs 1 --p-reads-per-batch 2000.
- Every subprocess wrapped with macOS `/usr/bin/time -l` to log wall time and
  peak RSS (MB) to `results/resource_logs/multiverse_resource_log.jsonl`.
- Stage A (import -> optional Cutadapt -> denoising/clustering, 9 unique runs
  per BioProject) is cached and reused across Stage B (24 NB classifications).
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import json
import os
import re
import statistics
import subprocess
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
DEFAULT_MAMBA_ROOT = Path.home() / ".bioinfo_mamba"
DEFAULT_REFS_DIR = PROJECT_ROOT / "refs"
DEFAULT_WORK_DIR = PROJECT_ROOT / "data" / "qiime2_work"
DEFAULT_META_DIR = PROJECT_ROOT / "data" / "tier2_metadata"
DEFAULT_FASTQ_DIR = PROJECT_ROOT / "data" / "raw_fastq"
DEFAULT_LOG_JSONL = (
    PROJECT_ROOT / "results" / "resource_logs" / "multiverse_resource_log.jsonl"
)

RAM_CAP_MB = 14336.0  # 14 GiB M4 effective RAM limit
PRIMER_515F = "GTGYCAGCMGCCGCGGTAA"
PRIMER_806R = "GGACTACNVGGGTWTCTAAT"

# Empirically calibrated dataset QC profiles from pre-implementation FASTQ audit:
# - PRJEB34168: uniform 251x251 bp, primers already stripped, Q32+ through 240/220 bp.
# - PRJNA642975: heterogeneous 184/190/250 bp with 806R on 86/86 R2 and 515F on 49/86 R1;
#   post-Cutadapt 5th percentile lengths are R1=183 bp, R2=164 bp (all 86 samples retained).
DATASET_CONFIGS: Dict[str, Dict] = {
    "PRJEB34168": {
        "needs_cutadapt": False,
        "QC_lenient": {
            "dada2_trunc_f": 240,
            "dada2_trunc_r": 220,
            "dada2_trunc_q": 2,
            "qscore_min_quality": 4,
            "deblur_trim_length": 240,
        },
        "QC_strict": {
            "dada2_trunc_f": 220,
            "dada2_trunc_r": 200,
            "dada2_trunc_q": 20,
            "qscore_min_quality": 20,
            "deblur_trim_length": 220,
        },
    },
    "PRJNA642975": {
        "needs_cutadapt": True,
        "QC_lenient": {
            "dada2_trunc_f": 180,
            "dada2_trunc_r": 160,
            "dada2_trunc_q": 2,
            "qscore_min_quality": 4,
            "deblur_trim_length": 230,
        },
        "QC_strict": {
            "dada2_trunc_f": 170,
            "dada2_trunc_r": 155,
            "dada2_trunc_q": 20,
            "qscore_min_quality": 20,
            "deblur_trim_length": 220,
        },
    },
}

CLASSIFIER_PREFIXES: Dict[str, str] = {
    "silva-138.2": "silva-138.2-515-806-nb",
    "silva-138": "silva-138-515-806-nb",
    "gg2-2024.09": "gg2-2024.09-515-806-nb",
    "gg-13-8": "gg-13-8-515-806-nb",
}


@dataclass(frozen=True)
class MultiverseCondition:
    """Single condition in the structured 24-condition Multiverse design matrix."""

    condition_id: str
    bioproject: str
    qiime_env: str
    env_tag: str
    qc_profile: str
    denoiser: str
    reference_db: str
    design_block: str

    @property
    def stage_a_key(self) -> str:
        """Cache key for denoising/clustering output reused across DBs."""
        return f"{self.bioproject}__{self.env_tag}__{self.qc_profile}__{self.denoiser}"


def env_to_tag(qiime_env: str) -> str:
    if qiime_env == "qiime2-2026.10":
        return "q2026"
    if qiime_env == "qiime2-2024.5":
        return "q2024"
    raise ValueError(f"Unsupported QIIME 2 environment: {qiime_env}")


def resolve_classifier_path(
    reference_db: str, qiime_env: str, refs_dir: Path = DEFAULT_REFS_DIR
) -> Path:
    """Return the exact scikit-learn-matched V4 classifier .qza path for an env."""
    if reference_db not in CLASSIFIER_PREFIXES:
        raise ValueError(f"Unknown reference DB: {reference_db}")
    tag = env_to_tag(qiime_env)
    return refs_dir / f"{CLASSIFIER_PREFIXES[reference_db]}-{tag}.qza"


def build_multiverse_conditions(bioproject: str) -> List[MultiverseCondition]:
    """Construct the 24 structured orthogonal Multiverse conditions for a BioProject."""
    if bioproject not in DATASET_CONFIGS:
        raise ValueError(f"Unsupported BioProject: {bioproject}")

    conditions: List[MultiverseCondition] = []
    idx = 1

    # Block 1: 18 core orthogonal conditions (q2026 x 2 QC x 3 denoisers x 3 primary DBs)
    for qc in ("QC_lenient", "QC_strict"):
        for denoiser in ("dada2", "deblur", "vsearch97"):
            for db in ("silva-138.2", "silva-138", "gg2-2024.09"):
                conditions.append(
                    MultiverseCondition(
                        condition_id=f"C{idx:02d}",
                        bioproject=bioproject,
                        qiime_env="qiime2-2026.10",
                        env_tag="q2026",
                        qc_profile=qc,
                        denoiser=denoiser,
                        reference_db=db,
                        design_block="core_orthogonal",
                    )
                )
                idx += 1

    # Block 2: +3 legacy reference DB conditions (q2026 x QC_strict x 3 denoisers x gg-13-8)
    for denoiser in ("dada2", "deblur", "vsearch97"):
        conditions.append(
            MultiverseCondition(
                condition_id=f"C{idx:02d}",
                bioproject=bioproject,
                qiime_env="qiime2-2026.10",
                env_tag="q2026",
                qc_profile="QC_strict",
                denoiser=denoiser,
                reference_db="gg-13-8",
                design_block="legacy_db",
            )
        )
        idx += 1

    # Block 3: +3 software version isolation conditions (q2024 x QC_strict x 3 denoisers x gg2-2024.09)
    for denoiser in ("dada2", "deblur", "vsearch97"):
        conditions.append(
            MultiverseCondition(
                condition_id=f"C{idx:02d}",
                bioproject=bioproject,
                qiime_env="qiime2-2024.5",
                env_tag="q2024",
                qc_profile="QC_strict",
                denoiser=denoiser,
                reference_db="gg2-2024.09",
                design_block="legacy_version",
            )
        )
        idx += 1

    return conditions


def _mamba_qiime_prefix(env_name: str) -> List[str]:
    return ["micromamba", "run", "-n", env_name, "qiime"]


def build_import_command(
    env_name: str, manifest_tsv: Path, out_demux: Path
) -> List[str]:
    return _mamba_qiime_prefix(env_name) + [
        "tools",
        "import",
        "--type",
        "SampleData[PairedEndSequencesWithQuality]",
        "--input-path",
        str(manifest_tsv),
        "--output-path",
        str(out_demux),
        "--input-format",
        "PairedEndFastqManifestPhred33V2",
    ]


def build_cutadapt_command(
    env_name: str,
    demux_qza: Path,
    out_trimmed: Path,
    out_stats: Optional[Path] = None,
) -> List[str]:
    cmd = _mamba_qiime_prefix(env_name) + [
        "cutadapt",
        "trim-paired",
        "--i-demultiplexed-sequences",
        str(demux_qza),
        "--p-front-f",
        PRIMER_515F,
        "--p-front-r",
        PRIMER_806R,
        "--p-no-discard-untrimmed",
        "--p-minimum-length",
        "150",
        "--p-cores",
        "4",
        "--o-trimmed-sequences",
        str(out_trimmed),
    ]
    if env_name == "qiime2-2026.10":
        stats_path = out_stats or out_trimmed.with_name("demux_cutadapt_stats.qza")
        cmd += ["--o-stats", str(stats_path)]
    return cmd


def build_dada2_command(
    env_name: str,
    demux_qza: Path,
    qc_params: Dict[str, int],
    out_table: Path,
    out_seqs: Path,
    out_stats: Path,
    out_base_stats: Optional[Path] = None,
) -> List[str]:
    cmd = _mamba_qiime_prefix(env_name) + [
        "dada2",
        "denoise-paired",
        "--i-demultiplexed-seqs",
        str(demux_qza),
        "--p-trunc-len-f",
        str(qc_params["dada2_trunc_f"]),
        "--p-trunc-len-r",
        str(qc_params["dada2_trunc_r"]),
        "--p-trunc-q",
        str(qc_params["dada2_trunc_q"]),
        "--p-max-ee-f",
        "2.0",
        "--p-max-ee-r",
        "2.0",
        "--p-n-threads",
        "4",
        "--o-table",
        str(out_table),
        "--o-representative-sequences",
        str(out_seqs),
        "--o-denoising-stats",
        str(out_stats),
    ]
    if env_name == "qiime2-2026.10":
        bt_path = out_base_stats or out_stats.with_name("dada2_base_transition_stats.qza")
        cmd += ["--o-base-transition-stats", str(bt_path)]
    return cmd


def build_vsearch_merge_command(
    env_name: str, demux_qza: Path, out_merged: Path, out_unmerged: Path
) -> List[str]:
    return _mamba_qiime_prefix(env_name) + [
        "vsearch",
        "merge-pairs",
        "--i-demultiplexed-seqs",
        str(demux_qza),
        "--p-threads",
        "4",
        "--o-merged-sequences",
        str(out_merged),
        "--o-unmerged-sequences",
        str(out_unmerged),
    ]


def build_qscore_filter_command(
    env_name: str,
    merged_qza: Path,
    min_quality: int,
    out_filtered: Path,
    out_stats: Path,
) -> List[str]:
    return _mamba_qiime_prefix(env_name) + [
        "quality-filter",
        "q-score",
        "--i-demux",
        str(merged_qza),
        "--p-min-quality",
        str(min_quality),
        "--o-filtered-sequences",
        str(out_filtered),
        "--o-filter-stats",
        str(out_stats),
    ]


def build_deblur_command(
    env_name: str,
    filtered_qza: Path,
    trim_length: int,
    out_table: Path,
    out_seqs: Path,
    out_stats: Path,
) -> List[str]:
    return _mamba_qiime_prefix(env_name) + [
        "deblur",
        "denoise-16S",
        "--i-demultiplexed-seqs",
        str(filtered_qza),
        "--p-trim-length",
        str(trim_length),
        "--p-sample-stats",
        "--p-jobs-to-start",
        "2",
        "--o-table",
        str(out_table),
        "--o-representative-sequences",
        str(out_seqs),
        "--o-stats",
        str(out_stats),
    ]


def build_vsearch_derep_command(
    env_name: str,
    filtered_qza: Path,
    out_table: Path,
    out_seqs: Path,
) -> List[str]:
    return _mamba_qiime_prefix(env_name) + [
        "vsearch",
        "dereplicate-sequences",
        "--i-sequences",
        str(filtered_qza),
        "--o-dereplicated-table",
        str(out_table),
        "--o-dereplicated-sequences",
        str(out_seqs),
    ]


def build_vsearch_cluster_command(
    env_name: str,
    derep_table: Path,
    derep_seqs: Path,
    out_table: Path,
    out_seqs: Path,
) -> List[str]:
    return _mamba_qiime_prefix(env_name) + [
        "vsearch",
        "cluster-features-de-novo",
        "--i-table",
        str(derep_table),
        "--i-sequences",
        str(derep_seqs),
        "--p-perc-identity",
        "0.97",
        "--p-threads",
        "4",
        "--o-clustered-table",
        str(out_table),
        "--o-clustered-sequences",
        str(out_seqs),
    ]


def build_vsearch_uchime_command(
    env_name: str,
    otu_table: Path,
    otu_seqs: Path,
    out_chimeras: Path,
    out_nonchimeras: Path,
    out_stats: Path,
) -> List[str]:
    return _mamba_qiime_prefix(env_name) + [
        "vsearch",
        "uchime-denovo",
        "--i-table",
        str(otu_table),
        "--i-sequences",
        str(otu_seqs),
        "--o-chimeras",
        str(out_chimeras),
        "--o-nonchimeras",
        str(out_nonchimeras),
        "--o-stats",
        str(out_stats),
    ]


def build_filter_nonchimeric_table_command(
    env_name: str,
    otu_table: Path,
    nonchimeras_qza: Path,
    out_table: Path,
) -> List[str]:
    return _mamba_qiime_prefix(env_name) + [
        "feature-table",
        "filter-features",
        "--i-table",
        str(otu_table),
        "--m-metadata-file",
        str(nonchimeras_qza),
        "--o-filtered-table",
        str(out_table),
    ]


def build_filter_nonchimeric_seqs_command(
    env_name: str,
    otu_seqs: Path,
    nonchimeras_qza: Path,
    out_seqs: Path,
) -> List[str]:
    return _mamba_qiime_prefix(env_name) + [
        "feature-table",
        "filter-seqs",
        "--i-data",
        str(otu_seqs),
        "--m-metadata-file",
        str(nonchimeras_qza),
        "--o-filtered-data",
        str(out_seqs),
    ]


def build_classify_command(
    env_name: str,
    classifier_qza: Path,
    rep_seqs_qza: Path,
    out_tax: Path,
) -> List[str]:
    return _mamba_qiime_prefix(env_name) + [
        "feature-classifier",
        "classify-sklearn",
        "--i-classifier",
        str(classifier_qza),
        "--i-reads",
        str(rep_seqs_qza),
        "--p-n-jobs",
        "1",
        "--p-reads-per-batch",
        "2000",
        "--o-classification",
        str(out_tax),
    ]


def parse_macos_time_stderr(stderr_text: str) -> Dict[str, Optional[float]]:
    """Parse macOS `/usr/bin/time -l` stderr output into peak RSS (MB) metrics."""
    rss_match = re.search(r"(\d+)\s+maximum resident set size", stderr_text)
    fp_match = re.search(r"(\d+)\s+peak memory footprint", stderr_text)
    rss_mb = round(int(rss_match.group(1)) / (1024 * 1024), 2) if rss_match else None
    fp_mb = round(int(fp_match.group(1)) / (1024 * 1024), 2) if fp_match else None
    exceeded = bool(rss_mb is not None and rss_mb > RAM_CAP_MB)
    return {
        "peak_rss_mb": rss_mb,
        "peak_footprint_mb": fp_mb,
        "exceeded_14gb_cap": exceeded,
    }


def annotate_fastq_read_len_batch(
    m2_in_tsv: Path, fastq_dir: Path, out_tsv: Path
) -> Dict[str, int]:
    """Append empirical `median_r1_len` and `fastq_read_len_batch` columns to M2 metadata."""
    with m2_in_tsv.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise ValueError(f"Empty metadata file: {m2_in_tsv}")

    counts: Dict[str, int] = {}
    out_fields = list(rows[0].keys())
    for col in ("median_r1_len", "fastq_read_len_batch"):
        if col not in out_fields:
            out_fields.append(col)

    for row in rows:
        run_acc = row.get("run_accession", "")
        fq1 = fastq_dir / f"{run_acc}_1.fastq.gz"
        med_len = 0
        if fq1.exists():
            lens: List[int] = []
            with gzip.open(fq1, "rt", encoding="utf-8", errors="ignore") as fh:
                for _ in range(50):
                    header = fh.readline()
                    if not header:
                        break
                    seq = fh.readline().strip()
                    fh.readline()
                    fh.readline()
                    if seq:
                        lens.append(len(seq))
            if lens:
                med_len = int(statistics.median(lens))
        batch = "long_250" if med_len >= 220 else "short_184_190"
        row["median_r1_len"] = str(med_len)
        row["fastq_read_len_batch"] = batch
        counts[batch] = counts.get(batch, 0) + 1

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=out_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return counts


def run_timed_step(
    step_name: str,
    bioproject: str,
    env_name: str,
    cmd: Sequence[str],
    expected_outputs: Sequence[Path],
    log_jsonl: Path,
    mamba_root: Path = DEFAULT_MAMBA_ROOT,
    dry_run: bool = False,
) -> Dict:
    """Execute one serial step wrapped in `/usr/bin/time -l` with idempotent caching."""
    if all(p.exists() and p.stat().st_size > 0 for p in expected_outputs):
        return {
            "step": step_name,
            "bioproject": bioproject,
            "env": env_name,
            "status": "cached",
            "elapsed_sec": 0.0,
            "peak_rss_mb": None,
        }

    for p in expected_outputs:
        p.parent.mkdir(parents=True, exist_ok=True)

    if dry_run:
        print(f"[DRY-RUN] {step_name} ({env_name}): {' '.join(cmd)}")
        return {
            "step": step_name,
            "bioproject": bioproject,
            "env": env_name,
            "status": "dry_run",
            "elapsed_sec": 0.0,
            "peak_rss_mb": None,
        }

    env = os.environ.copy()
    env["MAMBA_ROOT_PREFIX"] = str(mamba_root)
    wrapped = ["/usr/bin/time", "-l"] + list(cmd)
    t0 = time.monotonic()
    print(f"[RUN] {step_name} ({env_name})...", flush=True)
    proc = subprocess.run(wrapped, env=env, capture_output=True, text=True)
    elapsed = round(time.monotonic() - t0, 2)
    mem = parse_macos_time_stderr(proc.stderr)

    record = {
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "step": step_name,
        "bioproject": bioproject,
        "env": env_name,
        "returncode": proc.returncode,
        "elapsed_sec": elapsed,
        "peak_rss_mb": mem["peak_rss_mb"],
        "peak_footprint_mb": mem["peak_footprint_mb"],
        "exceeded_14gb_cap": mem["exceeded_14gb_cap"],
        "outputs": [str(p) for p in expected_outputs],
    }

    log_jsonl.parent.mkdir(parents=True, exist_ok=True)
    with log_jsonl.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(record) + "\n")

    if proc.returncode != 0:
        err_tail = "\n".join(proc.stderr.splitlines()[-30:])
        raise RuntimeError(
            f"Step '{step_name}' failed (rc={proc.returncode}, {elapsed}s):\n{err_tail}"
        )

    print(
        f"[OK]  {step_name}: {elapsed}s, peak_rss={mem['peak_rss_mb']} MB",
        flush=True,
    )
    return record


def ensure_stage_a(
    cond: MultiverseCondition,
    work_dir: Path,
    meta_dir: Path,
    log_jsonl: Path,
    mamba_root: Path,
    dry_run: bool,
) -> Dict[str, Path]:
    """Run (or reuse cached) Stage A import -> Cutadapt -> denoising/OTU artifacts."""
    bp = cond.bioproject
    cfg = DATASET_CONFIGS[bp]
    qc_params = cfg[cond.qc_profile]
    bp_work = work_dir / bp / cond.env_tag
    manifest = meta_dir / bp / "manifest_pe33.tsv"

    # 1. Import paired-end FASTQs into env-specific demux.qza
    demux_qza = bp_work / "demux_paired.qza"
    run_timed_step(
        step_name=f"{bp}_{cond.env_tag}_import",
        bioproject=bp,
        env_name=cond.qiime_env,
        cmd=build_import_command(cond.qiime_env, manifest, demux_qza),
        expected_outputs=[demux_qza],
        log_jsonl=log_jsonl,
        mamba_root=mamba_root,
        dry_run=dry_run,
    )

    # 2. Optional Cutadapt primer removal (required for PRJNA642975)
    active_demux = demux_qza
    if cfg["needs_cutadapt"]:
        trimmed_qza = bp_work / "demux_cutadapt_trimmed.qza"
        cut_stats_qza = bp_work / "demux_cutadapt_stats.qza"
        cut_expected = (
            [trimmed_qza, cut_stats_qza]
            if cond.qiime_env == "qiime2-2026.10"
            else [trimmed_qza]
        )
        run_timed_step(
            step_name=f"{bp}_{cond.env_tag}_cutadapt",
            bioproject=bp,
            env_name=cond.qiime_env,
            cmd=build_cutadapt_command(
                cond.qiime_env, demux_qza, trimmed_qza, cut_stats_qza
            ),
            expected_outputs=cut_expected,
            log_jsonl=log_jsonl,
            mamba_root=mamba_root,
            dry_run=dry_run,
        )
        active_demux = trimmed_qza

    stage_dir = bp_work / f"{cond.qc_profile}__{cond.denoiser}"
    table_qza = stage_dir / "table.qza"
    rep_seqs_qza = stage_dir / "rep_seqs.qza"

    if cond.denoiser == "dada2":
        stats_qza = stage_dir / "dada2_stats.qza"
        bt_stats_qza = stage_dir / "dada2_base_transition_stats.qza"
        dada_expected = (
            [table_qza, rep_seqs_qza, stats_qza, bt_stats_qza]
            if cond.qiime_env == "qiime2-2026.10"
            else [table_qza, rep_seqs_qza, stats_qza]
        )
        run_timed_step(
            step_name=f"{cond.stage_a_key}_dada2",
            bioproject=bp,
            env_name=cond.qiime_env,
            cmd=build_dada2_command(
                cond.qiime_env,
                active_demux,
                qc_params,
                table_qza,
                rep_seqs_qza,
                stats_qza,
                bt_stats_qza,
            ),
            expected_outputs=dada_expected,
            log_jsonl=log_jsonl,
            mamba_root=mamba_root,
            dry_run=dry_run,
        )
        return {"table": table_qza, "rep_seqs": rep_seqs_qza, "stats": stats_qza}

    # Shared merged + q-score filtered reads for Deblur and VSEARCH_97
    merged_dir = bp_work / "merged_shared"
    merged_qza = merged_dir / "merged_reads.qza"
    unmerged_qza = merged_dir / "unmerged_reads.qza"
    run_timed_step(
        step_name=f"{bp}_{cond.env_tag}_vsearch_merge",
        bioproject=bp,
        env_name=cond.qiime_env,
        cmd=build_vsearch_merge_command(
            cond.qiime_env, active_demux, merged_qza, unmerged_qza
        ),
        expected_outputs=[merged_qza, unmerged_qza],
        log_jsonl=log_jsonl,
        mamba_root=mamba_root,
        dry_run=dry_run,
    )

    qfilt_qza = merged_dir / f"qfiltered_{cond.qc_profile}.qza"
    qfilt_stats = merged_dir / f"qfiltered_{cond.qc_profile}_stats.qza"
    run_timed_step(
        step_name=f"{bp}_{cond.env_tag}_{cond.qc_profile}_qscore",
        bioproject=bp,
        env_name=cond.qiime_env,
        cmd=build_qscore_filter_command(
            cond.qiime_env,
            merged_qza,
            qc_params["qscore_min_quality"],
            qfilt_qza,
            qfilt_stats,
        ),
        expected_outputs=[qfilt_qza, qfilt_stats],
        log_jsonl=log_jsonl,
        mamba_root=mamba_root,
        dry_run=dry_run,
    )

    if cond.denoiser == "deblur":
        stats_qza = stage_dir / "deblur_stats.qza"
        run_timed_step(
            step_name=f"{cond.stage_a_key}_deblur",
            bioproject=bp,
            env_name=cond.qiime_env,
            cmd=build_deblur_command(
                cond.qiime_env,
                qfilt_qza,
                qc_params["deblur_trim_length"],
                table_qza,
                rep_seqs_qza,
                stats_qza,
            ),
            expected_outputs=[table_qza, rep_seqs_qza, stats_qza],
            log_jsonl=log_jsonl,
            mamba_root=mamba_root,
            dry_run=dry_run,
        )
        return {"table": table_qza, "rep_seqs": rep_seqs_qza, "stats": stats_qza}

    if cond.denoiser == "vsearch97":
        derep_table = stage_dir / "derep_table.qza"
        derep_seqs = stage_dir / "derep_seqs.qza"
        run_timed_step(
            step_name=f"{cond.stage_a_key}_derep",
            bioproject=bp,
            env_name=cond.qiime_env,
            cmd=build_vsearch_derep_command(
                cond.qiime_env, qfilt_qza, derep_table, derep_seqs
            ),
            expected_outputs=[derep_table, derep_seqs],
            log_jsonl=log_jsonl,
            mamba_root=mamba_root,
            dry_run=dry_run,
        )

        raw_otu_table = stage_dir / "otu97_raw_table.qza"
        raw_otu_seqs = stage_dir / "otu97_raw_seqs.qza"
        run_timed_step(
            step_name=f"{cond.stage_a_key}_cluster97",
            bioproject=bp,
            env_name=cond.qiime_env,
            cmd=build_vsearch_cluster_command(
                cond.qiime_env, derep_table, derep_seqs, raw_otu_table, raw_otu_seqs
            ),
            expected_outputs=[raw_otu_table, raw_otu_seqs],
            log_jsonl=log_jsonl,
            mamba_root=mamba_root,
            dry_run=dry_run,
        )

        chimeras_qza = stage_dir / "uchime_chimeras.qza"
        nonchimeras_qza = stage_dir / "uchime_nonchimeras.qza"
        uchime_stats = stage_dir / "uchime_stats.qza"
        run_timed_step(
            step_name=f"{cond.stage_a_key}_uchime",
            bioproject=bp,
            env_name=cond.qiime_env,
            cmd=build_vsearch_uchime_command(
                cond.qiime_env,
                raw_otu_table,
                raw_otu_seqs,
                chimeras_qza,
                nonchimeras_qza,
                uchime_stats,
            ),
            expected_outputs=[chimeras_qza, nonchimeras_qza, uchime_stats],
            log_jsonl=log_jsonl,
            mamba_root=mamba_root,
            dry_run=dry_run,
        )

        run_timed_step(
            step_name=f"{cond.stage_a_key}_filter_nonchim_table",
            bioproject=bp,
            env_name=cond.qiime_env,
            cmd=build_filter_nonchimeric_table_command(
                cond.qiime_env, raw_otu_table, nonchimeras_qza, table_qza
            ),
            expected_outputs=[table_qza],
            log_jsonl=log_jsonl,
            mamba_root=mamba_root,
            dry_run=dry_run,
        )

        run_timed_step(
            step_name=f"{cond.stage_a_key}_filter_nonchim_seqs",
            bioproject=bp,
            env_name=cond.qiime_env,
            cmd=build_filter_nonchimeric_seqs_command(
                cond.qiime_env, raw_otu_seqs, nonchimeras_qza, rep_seqs_qza
            ),
            expected_outputs=[rep_seqs_qza],
            log_jsonl=log_jsonl,
            mamba_root=mamba_root,
            dry_run=dry_run,
        )
        return {"table": table_qza, "rep_seqs": rep_seqs_qza, "stats": uchime_stats}

    raise ValueError(f"Unsupported denoiser: {cond.denoiser}")


def run_condition(
    cond: MultiverseCondition,
    work_dir: Path,
    meta_dir: Path,
    refs_dir: Path,
    log_jsonl: Path,
    mamba_root: Path,
    dry_run: bool,
) -> Dict[str, str]:
    """Execute Stage A (cached) + Stage B (Naive Bayes taxonomy) for one condition."""
    clf_path = resolve_classifier_path(cond.reference_db, cond.qiime_env, refs_dir)
    if not dry_run and not (clf_path.exists() and clf_path.stat().st_size > 0):
        raise FileNotFoundError(
            f"Missing V4 classifier for {cond.condition_id}: {clf_path}"
        )

    stage_a = ensure_stage_a(
        cond=cond,
        work_dir=work_dir,
        meta_dir=meta_dir,
        log_jsonl=log_jsonl,
        mamba_root=mamba_root,
        dry_run=dry_run,
    )

    tax_qza = (
        work_dir
        / cond.bioproject
        / "taxonomy"
        / f"{cond.condition_id}_{cond.env_tag}_{cond.qc_profile}_{cond.denoiser}_{cond.reference_db}_tax.qza"
    )
    run_timed_step(
        step_name=f"{cond.bioproject}_{cond.condition_id}_classify_{cond.reference_db}",
        bioproject=cond.bioproject,
        env_name=cond.qiime_env,
        cmd=build_classify_command(
            cond.qiime_env, clf_path, stage_a["rep_seqs"], tax_qza
        ),
        expected_outputs=[tax_qza],
        log_jsonl=log_jsonl,
        mamba_root=mamba_root,
        dry_run=dry_run,
    )
    return {
        **asdict(cond),
        "table_qza": str(stage_a["table"]),
        "rep_seqs_qza": str(stage_a["rep_seqs"]),
        "taxonomy_qza": str(tax_qza),
        "classifier_qza": str(clf_path),
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run M4 Mac serial Multiverse 16S primary analysis (48 conditions)."
    )
    parser.add_argument(
        "--bioprojects",
        nargs="+",
        default=["PRJEB34168", "PRJNA642975"],
        choices=["PRJEB34168", "PRJNA642975"],
        help="Tier 2 BioProjects to process.",
    )
    parser.add_argument(
        "--conditions",
        nargs="+",
        default=None,
        help="Optional subset of condition IDs (e.g., C03 C12 C22).",
    )
    parser.add_argument(
        "--only-ready-classifiers",
        action="store_true",
        help="Skip conditions whose V4 classifier .qza is not yet present in refs/.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print planned commands and classifier readiness without executing QIIME 2.",
    )
    parser.add_argument(
        "--work-dir", type=Path, default=DEFAULT_WORK_DIR
    )
    parser.add_argument(
        "--refs-dir", type=Path, default=DEFAULT_REFS_DIR
    )
    parser.add_argument(
        "--log-jsonl", type=Path, default=DEFAULT_LOG_JSONL
    )
    args = parser.parse_args(argv)

    # Always ensure auxiliary PRJNA642975 read-length batch metadata is generated
    m2_asd = DEFAULT_META_DIR / "PRJNA642975" / "metadata_M2_confounder_adjusted.tsv"
    m2_asd_batch = DEFAULT_META_DIR / "PRJNA642975" / "metadata_M2_with_seqbatch.tsv"
    if m2_asd.exists() and (DEFAULT_FASTQ_DIR / "PRJNA642975").exists() and not m2_asd_batch.exists():
        batch_counts = annotate_fastq_read_len_batch(
            m2_asd, DEFAULT_FASTQ_DIR / "PRJNA642975", m2_asd_batch
        )
        print(f"[META] Wrote {m2_asd_batch.name}: {batch_counts}")

    planned_records: List[Dict[str, str]] = []
    skipped = 0
    for bp in args.bioprojects:
        conds = build_multiverse_conditions(bp)
        if args.conditions:
            wanted = set(args.conditions)
            conds = [c for c in conds if c.condition_id in wanted]

        for cond in conds:
            clf = resolve_classifier_path(
                cond.reference_db, cond.qiime_env, args.refs_dir
            )
            clf_ready = clf.exists() and clf.stat().st_size > 0
            if args.only_ready_classifiers and not clf_ready:
                skipped += 1
                print(
                    f"[SKIP] {bp} {cond.condition_id} ({cond.reference_db}, {cond.env_tag}): "
                    f"waiting for {clf.name}"
                )
                continue
            rec = run_condition(
                cond=cond,
                work_dir=args.work_dir,
                meta_dir=DEFAULT_META_DIR,
                refs_dir=args.refs_dir,
                log_jsonl=args.log_jsonl,
                mamba_root=DEFAULT_MAMBA_ROOT,
                dry_run=args.dry_run,
            )
            planned_records.append(rec)

    manifest_out = args.work_dir / "multiverse_run_manifest.json"
    if not args.dry_run:
        manifest_out.parent.mkdir(parents=True, exist_ok=True)
        existing: Dict[str, Dict[str, str]] = {}
        if manifest_out.exists():
            for item in json.loads(manifest_out.read_text(encoding="utf-8")):
                existing[f"{item['bioproject']}_{item['condition_id']}"] = item
        for rec in planned_records:
            existing[f"{rec['bioproject']}_{rec['condition_id']}"] = rec
        manifest_out.write_text(
            json.dumps(list(existing.values()), indent=2), encoding="utf-8"
        )

    print(
        f"[DONE] Processed {len(planned_records)} conditions (skipped={skipped}, dry_run={args.dry_run})."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
