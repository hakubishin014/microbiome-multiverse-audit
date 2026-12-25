#!/usr/bin/env python3
"""Execute Phase 9A statistical revisions, 9 sensitivity experiments (432 PERMANOVA models),
PERMDISP (`betadisper`, 336 evaluations), taxon-dropout & Tier 1 cluster audits, and REML
singularity diagnostics.

Performs:
1. Maintains harmonized 1,440-spec multivariable DAA (`ALDEx2`, `ANCOM-BC2`, `DESeq2`, `LinDA`,
   `MaAsLin2`) with categorical `collection_year`, full-rank `PRJNA642975 M2` (+batch +year), and
   masked `NA`-LFC BH-FDR denominator parity in `ANCOM-BC2`.
2. Executes all 9 sensitivity experiments across 24 primary pipelines (432 PERMANOVA models):
   - `PRJNA642975_250bp_unadjusted` & `PRJNA642975_250bp_age_sex` (ASD n=8 vs NT n=41)
   - `PRJNA642975_ASD_2019_batch` (pure read-length within 2019: 8 short vs 8 long, n=16)
   - `PRJNA642975_ASD_short_year` (pure collection year within short reads: 29 vs 8, n=37)
   - `PRJNA642975_ASD_batch_unadjusted`, `ASD_batch_age_sex`, & `ASD_batch_year_adj` (n=45)
   - `PRJEB34168_CC_unadjusted` & `PRJEB34168_CC_adjusted` (complete-case BMI + cat. year, n=52)
3. Runs PERMDISP (`vegan::betadisper`, 336 evaluations) -> `betadisper_all_results.csv`.
4. Logs taxon-level NA dropout (`taxon_dropout_audit.csv`), Tier 1 BioProject-clustered sensitivity
   (`tier1_cluster_sensitivity.json`), and reproducible Phase 9A `lme4::lmer` REML singularity
   diagnostics (`reml_singularity_diagnostic.json`).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import json
import math
import os
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Sequence

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
DEFAULT_MAMBA_ROOT = Path.home() / ".bioinfo_mamba"
INDEX_CSV = PROJECT_ROOT / "results" / "primary_tables" / "multiverse_index.csv"
META_DIR = PROJECT_ROOT / "data" / "tier2_metadata"
DAA_DIR = PROJECT_ROOT / "results" / "multiverse_daa"
MAIN_CACHE_DIR = DAA_DIR / "unit_cache"
SENS_DIR = PROJECT_ROOT / "results" / "sensitivity_experiments"
SENS_CACHE_DIR = SENS_DIR / "cache"
R_ENGINE = PROJECT_ROOT / "scripts" / "06b_daa_methods.R"

FIVE_METHODS = ("ALDEx2", "ANCOM-BC2", "DESeq2", "LinDA", "MaAsLin2")


def _load_daa_orchestrator():
    spec = importlib.util.spec_from_file_location(
        "run_multiverse_daa", str(PROJECT_ROOT / "scripts" / "06_run_multiverse_daa.py")
    )
    mod = importlib.util.module_from_spec(spec)
    sys.modules["run_multiverse_daa"] = mod
    spec.loader.exec_module(mod)
    return mod


def build_sensitivity_frames(meta_dir: Path = META_DIR) -> Dict[str, Dict]:
    """Construct aligned metadata packages for collinearity & complete-case sensitivity analyses."""
    na_src = meta_dir / "PRJNA642975" / "metadata_M2_with_seqbatch.tsv"
    with na_src.open("r", encoding="utf-8") as fh:
        na_rows = list(csv.DictReader(fh, delimiter="\t"))

    eb_src = meta_dir / "PRJEB34168" / "metadata_M2_confounder_adjusted.tsv"
    with eb_src.open("r", encoding="utf-8") as fh:
        eb_rows = list(csv.DictReader(fh, delimiter="\t"))

    def pack(bioproject: str, tag: str, rows: List[Dict], covs: List[str], recode_fn=None) -> Dict:
        out_rows = []
        for r in rows:
            cb, grp = (
                recode_fn(r) if recode_fn else (str(r["case_binary"]), str(r["disease_group"]))
            )
            item = {
                "sample_id": r["sample-id"],
                "case_binary": str(cb),
                "disease_group": str(grp),
            }
            for c in covs:
                item[c] = str(r.get(c, ""))
            out_rows.append(item)
        return {
            "bioproject": bioproject,
            "experiment_id": tag,
            "covariates": list(covs),
            "rows": out_rows,
        }

    # 1A: Homogeneous 250 bp sub-cohort in PRJNA642975 (8 ASD vs 41 NT = 49)
    rows_250 = [r for r in na_rows if r.get("fastq_read_len_batch") == "long_250"]
    # 1B: Within-ASD batch contrast in PRJNA642975 (37 short_184_190 vs 8 long_250 = 45 ASD)
    rows_asd = [r for r in na_rows if r.get("disease_group") == "ASD"]
    recode_batch = lambda r: (
        ("1", "short_184_190")
        if r.get("fastq_read_len_batch") == "short_184_190"
        else ("0", "long_250")
    )
    # 1C: Year-matched 2019-only within-ASD read-length contrast (8 short_2019 vs 8 long_2019 = 16 ASD)
    rows_asd_2019 = [
        r
        for r in na_rows
        if r.get("disease_group") == "ASD" and str(r.get("collection_year", "")).strip() == "2019"
    ]
    # 1D: Read-length-matched short-only within-ASD collection-year contrast (29 in 2018 vs 8 in 2019 = 37 ASD)
    rows_asd_short = [
        r
        for r in na_rows
        if r.get("disease_group") == "ASD" and r.get("fastq_read_len_batch") == "short_184_190"
    ]
    recode_year = lambda r: (
        ("1", "Y2018") if str(r.get("collection_year", "")).strip() == "2018" else ("0", "Y2019")
    )
    # Complete-case subset in PRJEB34168 (n=52 excluding 13 samples missing BMI)
    rows_cc = [
        r
        for r in eb_rows
        if str(r.get("complete_case_all_confounders", "")).lower() == "true"
    ]

    return {
        "PRJNA642975_250bp_unadjusted": pack(
            "PRJNA642975", "PRJNA642975_250bp_unadjusted", rows_250, []
        ),
        "PRJNA642975_250bp_age_sex": pack(
            "PRJNA642975", "PRJNA642975_250bp_age_sex", rows_250, ["host_age", "host_sex"]
        ),
        "PRJNA642975_ASD_batch_unadjusted": pack(
            "PRJNA642975",
            "PRJNA642975_ASD_batch_unadjusted",
            rows_asd,
            [],
            recode_fn=recode_batch,
        ),
        "PRJNA642975_ASD_batch_age_sex": pack(
            "PRJNA642975",
            "PRJNA642975_ASD_batch_age_sex",
            rows_asd,
            ["host_age", "host_sex"],
            recode_fn=recode_batch,
        ),
        "PRJNA642975_ASD_batch_year_adj": pack(
            "PRJNA642975",
            "PRJNA642975_ASD_batch_year_adj",
            rows_asd,
            ["host_age", "host_sex", "collection_year"],
            recode_fn=recode_batch,
        ),
        "PRJNA642975_ASD_2019_batch": pack(
            "PRJNA642975",
            "PRJNA642975_ASD_2019_batch",
            rows_asd_2019,
            [],
            recode_fn=recode_batch,
        ),
        "PRJNA642975_ASD_short_year": pack(
            "PRJNA642975",
            "PRJNA642975_ASD_short_year",
            rows_asd_short,
            [],
            recode_fn=recode_year,
        ),
        "PRJEB34168_CC_unadjusted": pack(
            "PRJEB34168", "PRJEB34168_CC_unadjusted", rows_cc, []
        ),
        "PRJEB34168_CC_adjusted": pack(
            "PRJEB34168",
            "PRJEB34168_CC_adjusted",
            rows_cc,
            ["host_age", "host_sex", "host_bmi", "collection_year"],
        ),
    }


def _invoke_r_engine(
    genus_tsv: Path,
    meta_pkg: Dict,
    out_daa: Path,
    out_perm: Path = None,
    methods: str = "DESeq2,ALDEx2,ANCOM-BC2,LinDA,MaAsLin2",
    prevalences: str = "0.05,0.10",
    skip_permanova: bool = False,
    mamba_root: Path = DEFAULT_MAMBA_ROOT,
) -> None:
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
        env_bin = mamba_root / "envs" / "daa-stats" / "bin"
        env["PATH"] = f"{env_bin}:{env.get('PATH', '')}"
        rscript_bin = env_bin / "Rscript"
        base_cmd = [str(rscript_bin)] if rscript_bin.exists() else ["micromamba", "run", "-n", "daa-stats", "Rscript"]
        cmd = base_cmd + [
            str(R_ENGINE),
            "--genus-tsv",
            str(genus_tsv),
            "--meta-tsv",
            str(meta_tmp),
            "--covariates",
            ",".join(meta_pkg["covariates"]),
            "--prevalences",
            prevalences,
            "--methods",
            methods,
            "--out-daa",
            str(out_daa),
            "--seed",
            "42",
        ]
        if skip_permanova or out_perm is None:
            cmd.append("--skip-permanova")
        else:
            cmd.extend(["--out-perm", str(out_perm)])

        res = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(
                f"R engine failed ({genus_tsv.name}):\nSTDOUT: {res.stdout}\nSTDERR: {res.stderr}"
            )
    finally:
        meta_tmp.unlink(missing_ok=True)


def _replace_wilcoxon_with_maaslin2_in_cache(
    cache_daa_path: Path, genus_tsv: Path, meta_pkg: Dict, prevalences: str = "0.05,0.10"
) -> None:
    """Compute MaAsLin2 and replace Wilcoxon_CLR rows inside an existing cached _daa.tsv."""
    with cache_daa_path.open("r", encoding="utf-8") as fh:
        existing_rows = list(csv.DictReader(fh, delimiter="\t"))

    kept = [r for r in existing_rows if r.get("method") != "Wilcoxon_CLR" and r.get("method") != "MaAsLin2"]

    with tempfile.NamedTemporaryFile(suffix="_maaslin2.tsv", delete=False) as tf:
        tmp_out = Path(tf.name)
    try:
        _invoke_r_engine(
            genus_tsv=genus_tsv,
            meta_pkg=meta_pkg,
            out_daa=tmp_out,
            out_perm=None,
            methods="MaAsLin2",
            prevalences=prevalences,
            skip_permanova=True,
        )
        with tmp_out.open("r", encoding="utf-8") as fh:
            maas_rows = list(csv.DictReader(fh, delimiter="\t"))
    finally:
        tmp_out.unlink(missing_ok=True)

    combined = kept + maas_rows
    fieldnames = ["prevalence", "method", "genus", "lfc", "se", "stat", "p_value", "q_value", "converged"]
    with cache_daa_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(combined)


def update_main_1440_grid(workers: int = 4) -> None:
    """Update main 144-unit cache to harmonized M1 + MaAsLin2 and rebuild merged outputs."""
    daa_mod = _load_daa_orchestrator()
    units = daa_mod.build_permanova_specs(INDEX_CSV)
    SENS_CACHE_DIR.mkdir(parents=True, exist_ok=True)

    # Step A: Archive M0 Wilcoxon_CLR reference before replacing it
    m0_wilcox_out = DAA_DIR / "m0_wilcoxon_clr_reference.tsv.gz"
    if not m0_wilcox_out.exists():
        wilcox_records = []
        for u in units:
            if u.metadata_condition != "M0_unadjusted":
                continue
            p = MAIN_CACHE_DIR / f"{u.job_id}_daa.tsv"
            if p.exists():
                with p.open("r", encoding="utf-8") as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        if r.get("method") == "Wilcoxon_CLR":
                            wilcox_records.append(
                                {
                                    "bioproject": u.bioproject,
                                    "condition_id": u.condition_id,
                                    **r,
                                }
                            )
        if wilcox_records:
            with gzip.open(m0_wilcox_out, "wt", encoding="utf-8", newline="") as gz:
                writer = csv.DictWriter(
                    gz, fieldnames=list(wilcox_records[0].keys()), delimiter="\t"
                )
                writer.writeheader()
                writer.writerows(wilcox_records)
            print(f"[ARCHIVE] Saved {len(wilcox_records)} M0 Wilcoxon_CLR rows -> {m0_wilcox_out.name}")

    # Step B: Rescue legacy PRJEB34168_Cxx_M1_normalized (which was n=52 CC_unadjusted!) into SENS_CACHE_DIR
    for u in units:
        if u.bioproject == "PRJEB34168" and u.metadata_condition == "M1_normalized":
            old_daa = MAIN_CACHE_DIR / f"{u.job_id}_daa.tsv"
            old_perm = MAIN_CACHE_DIR / f"{u.job_id}_perm.tsv"
            cc_daa = SENS_CACHE_DIR / f"PRJEB34168_{u.condition_id}_CC_unadjusted_daa.tsv"
            cc_perm = SENS_CACHE_DIR / f"PRJEB34168_{u.condition_id}_CC_unadjusted_perm.tsv"
            if old_perm.exists() and not cc_perm.exists():
                with old_perm.open("r", encoding="utf-8") as fh:
                    perm_rows = list(csv.DictReader(fh, delimiter="\t"))
                if perm_rows and str(perm_rows[0].get("n_samples")) == "52":
                    shutil.copy2(old_perm, cc_perm)
                    if old_daa.exists():
                        shutil.copy2(old_daa, cc_daa)
                    # Remove old n=52 M1 cache so harmonized n=65 M1 runs cleanly
                    old_perm.unlink(missing_ok=True)
                    old_daa.unlink(missing_ok=True)

    # Step C: Update 120 unchanged units in parallel (replace Wilcoxon_CLR -> MaAsLin2)
    patch_tasks = []
    full_tasks = []
    for u in units:
        c_daa = MAIN_CACHE_DIR / f"{u.job_id}_daa.tsv"
        c_perm = MAIN_CACHE_DIR / f"{u.job_id}_perm.tsv"
        meta_pkg = daa_mod.prepare_metadata_frame(u.bioproject, u.metadata_condition, META_DIR)
        genus_path = PROJECT_ROOT / u.genus_tsv
        if c_daa.exists() and c_perm.exists():
            with c_daa.open("r", encoding="utf-8") as fh:
                methods_present = {r["method"] for r in csv.DictReader(fh, delimiter="\t")}
            if "MaAsLin2" not in methods_present or "Wilcoxon_CLR" in methods_present:
                patch_tasks.append((c_daa, genus_path, meta_pkg))
        else:
            full_tasks.append((u, c_daa, c_perm, genus_path, meta_pkg))

    print(
        f"[MAIN GRID] Fast MaAsLin2 patch units: {len(patch_tasks)} | Full 5-method units (PRJEB34168 M1 n=65): {len(full_tasks)}"
    )

    if patch_tasks:
        t0 = time.time()
        with ThreadPoolExecutor(max_workers=min(6, workers + 2)) as ex:
            futs = [
                ex.submit(_replace_wilcoxon_with_maaslin2_in_cache, cd, gp, mp, "0.05,0.10")
                for cd, gp, mp in patch_tasks
            ]
            for f in as_completed(futs):
                f.result()
        print(f"[MAIN GRID] Patched {len(patch_tasks)} units with MaAsLin2 in {time.time() - t0:.1f}s")

    if full_tasks:
        t0 = time.time()
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = {
                ex.submit(
                    _invoke_r_engine,
                    gp,
                    mp,
                    cd,
                    cp,
                    "DESeq2,ALDEx2,ANCOM-BC2,LinDA,MaAsLin2",
                    "0.05,0.10",
                    False,
                ): u.job_id
                for u, cd, cp, gp, mp in full_tasks
            }
            done = 0
            for f in as_completed(futs):
                f.result()
                done += 1
                if done % 6 == 0 or done == len(full_tasks):
                    print(f"  [MAIN FULL] {done}/{len(full_tasks)} completed ({time.time() - t0:.1f}s)")

    # Step D: Rebuild merged daa_all_results.tsv.gz & permanova_all_results.csv via 06_run_multiverse_daa
    summary = daa_mod.merge_cached_outputs(units, MAIN_CACHE_DIR, DAA_DIR)
    print(
        f"[MAIN MERGE] {summary['n_converged_specifications']}/{summary['n_daa_specifications']} specs converged "
        f"({summary['total_daa_taxon_rows']} taxon rows; {summary['total_permanova_rows']} PERMANOVA rows)"
    )


def run_sensitivity_experiments(workers: int = 4) -> Dict:
    """Execute all 9 collinearity, year-disentanglement & complete-case sensitivity experiments across 24 pipelines."""
    SENS_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    sens_frames = build_sensitivity_frames(META_DIR)
    with INDEX_CSV.open("r", encoding="utf-8") as fh:
        idx_rows = list(csv.DictReader(fh))

    patch_cc = []
    run_tasks = []
    for exp_id, meta_pkg in sens_frames.items():
        bp = meta_pkg["bioproject"]
        bp_tables = [r for r in idx_rows if r["bioproject"] == bp]
        for r in bp_tables:
            cid = r["condition_id"]
            genus_path = PROJECT_ROOT / r["genus_tsv"]
            c_daa = SENS_CACHE_DIR / f"{bp}_{cid}_{exp_id.replace(bp + '_', '')}_daa.tsv"
            c_perm = SENS_CACHE_DIR / f"{bp}_{cid}_{exp_id.replace(bp + '_', '')}_perm.tsv"
            if c_daa.exists() and c_perm.exists():
                with c_daa.open("r", encoding="utf-8") as fh:
                    m_set = {row["method"] for row in csv.DictReader(fh, delimiter="\t")}
                if "MaAsLin2" not in m_set or "Wilcoxon_CLR" in m_set:
                    # Rescued CC_unadjusted had 0.05 and 0.10; keep 0.10 consistent or patch both
                    patch_cc.append((c_daa, genus_path, meta_pkg))
            else:
                run_tasks.append((exp_id, cid, genus_path, meta_pkg, c_daa, c_perm))

    if patch_cc:
        print(f"[SENSITIVITY] Patching {len(patch_cc)} rescued CC_unadjusted cache files with MaAsLin2...")
        with ThreadPoolExecutor(max_workers=min(6, workers + 2)) as ex:
            futs = [
                ex.submit(_replace_wilcoxon_with_maaslin2_in_cache, cd, gp, mp, "0.05,0.10")
                for cd, gp, mp in patch_cc
            ]
            for f in as_completed(futs):
                f.result()

    if run_tasks:
        print(f"[SENSITIVITY] Running {len(run_tasks)} sensitivity (table x subcohort) units across {workers} workers...")
        t0 = time.time()
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = {
                ex.submit(
                    _invoke_r_engine,
                    gp,
                    mp,
                    cd,
                    cp,
                    "DESeq2,ALDEx2,ANCOM-BC2,LinDA,MaAsLin2",
                    "0.10",
                    False,
                ): f"{exp_id}_{cid}"
                for exp_id, cid, gp, mp, cd, cp in run_tasks
            }
            done = 0
            for f in as_completed(futs):
                f.result()
                done += 1
                if done % 20 == 0 or done == len(run_tasks):
                    print(f"  [SENS] {done}/{len(run_tasks)} completed ({time.time() - t0:.1f}s)")

    # Summarize PERMANOVA & benchmark genera across all sensitivity experiments (at prevalence 0.10)
    perm_summary_rows = []
    perm_agg = defaultdict(list)
    daa_agg = defaultdict(list)

    target_genera = {
        "PRJNA642975": [
            "Bacteroides",
            "Faecalibacterium",
            "Unclassified_f__Lachnospiraceae",
            "Akkermansia",
            "Acinetobacter",
            "Prevotella",
            "Paraprevotella",
        ],
        "PRJEB34168": [
            "Coprococcus",
            "Bacteroides",
            "Paraprevotella",
            "Unclassified_f__Ruminococcaceae",
            "Faecalibacterium",
        ],
    }

    for exp_id, meta_pkg in sens_frames.items():
        bp = meta_pkg["bioproject"]
        short_tag = exp_id.replace(bp + "_", "")
        bp_tables = [r for r in idx_rows if r["bioproject"] == bp]
        for r in bp_tables:
            cid = r["condition_id"]
            c_daa = SENS_CACHE_DIR / f"{bp}_{cid}_{short_tag}_daa.tsv"
            c_perm = SENS_CACHE_DIR / f"{bp}_{cid}_{short_tag}_perm.tsv"
            with c_perm.open("r", encoding="utf-8") as fh:
                for pr in csv.DictReader(fh, delimiter="\t"):
                    perm_summary_rows.append({"experiment_id": exp_id, "condition_id": cid, **pr})
                    if pr["term"] == "case_binary":
                        perm_agg[(exp_id, pr["distance"])].append(
                            (float(pr["R2"]) * 100.0, float(pr["p_value"]))
                        )
            with c_daa.open("r", encoding="utf-8") as fh:
                for dr in csv.DictReader(fh, delimiter="\t"):
                    if abs(float(dr["prevalence"]) - 0.10) > 1e-6:
                        continue
                    g = dr["genus"]
                    if g in target_genera[bp] and dr["lfc"] != "NA" and dr["q_value"] != "NA":
                        daa_agg[(exp_id, g)].append(
                            (dr["method"], float(dr["lfc"]), float(dr["q_value"]))
                        )

    with (SENS_DIR / "sensitivity_permanova.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(perm_summary_rows[0].keys()))
        w.writeheader()
        w.writerows(perm_summary_rows)

    perm_summary_json = {}
    for (exp_id, dist), vals in sorted(perm_agg.items()):
        r2s = [v[0] for v in vals]
        sigs = [1 for v in vals if v[1] < 0.05]
        perm_summary_json.setdefault(exp_id, {})[dist] = {
            "n_pipelines": len(vals),
            "mean_r2_pct": round(statistics.mean(r2s), 2),
            "sd_r2_pct": round(statistics.stdev(r2s), 2) if len(r2s) > 1 else 0.0,
            "median_p": round(statistics.median(v[1] for v in vals), 4),
            "sig_pct": round(100.0 * len(sigs) / len(vals), 1),
        }

    benchmark_rows = []
    for (exp_id, g), entries in sorted(daa_agg.items()):
        n_tot = len(entries)
        lfcs = [e[1] for e in entries]
        sig_pos = sum(1 for _, l, q in entries if q < 0.05 and l > 0)
        sig_neg = sum(1 for _, l, q in entries if q < 0.05 and l < 0)
        benchmark_rows.append(
            {
                "experiment_id": exp_id,
                "genus": g,
                "n_specs_prev10": n_tot,
                "n_sig": sig_pos + sig_neg,
                "sig_pct": round(100.0 * (sig_pos + sig_neg) / max(n_tot, 1), 2),
                "n_sig_pos": sig_pos,
                "n_sig_neg": sig_neg,
                "median_lfc": round(statistics.median(lfcs), 3),
                "iqr_lfc": round(
                    sorted(lfcs)[(3 * len(lfcs)) // 4] - sorted(lfcs)[len(lfcs) // 4], 3
                ),
            }
        )

    with (SENS_DIR / "sensitivity_benchmark_genera.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(benchmark_rows[0].keys()))
        w.writeheader()
        w.writerows(benchmark_rows)

    summary_payload = {
        "permanova": perm_summary_json,
        "benchmark_genera_prev10": benchmark_rows,
    }
    (SENS_DIR / "sensitivity_summary.json").write_text(
        json.dumps(summary_payload, indent=2), encoding="utf-8"
    )
    print(f"[SENSITIVITY] Wrote summary -> {SENS_DIR / 'sensitivity_summary.json'}")
    return summary_payload


def run_reml_vca(mamba_root: Path = DEFAULT_MAMBA_ROOT) -> None:
    """Fit lme4::lmer REML random-effects variance component models across all 1,440 specifications."""
    r_script = r"""
suppressPackageStartupMessages({
  library(lme4)
})
args <- commandArgs(trailingOnly = TRUE)
in_gz <- args[1]
out_csv <- args[2]

df <- read.delim(gzfile(in_gz), sep = "\t", stringsAsFactors = FALSE)
df <- df[!is.na(df$lfc) & !is.na(df$p_value) & is.finite(df$lfc) & is.finite(df$p_value), ]
df$neg_log10_p <- -log10(pmax(df$p_value, 1e-16))

# Standardize LFC within each specification (spec_id)
spec_means <- tapply(df$lfc, df$spec_id, mean)
spec_sds <- tapply(df$lfc, df$spec_id, sd)
spec_sds[is.na(spec_sds) | spec_sds < 1e-8] <- 1.0
df$z_lfc <- (df$lfc - spec_means[df$spec_id]) / spec_sds[df$spec_id]

axes <- c("daa_method", "metadata_condition", "reference_db", "denoiser", "qc_profile", "env_tag", "prevalence")
for (ax in axes) df[[ax]] <- as.factor(df[[ax]])

out_rows <- list()
for (bp in unique(df$bioproject)) {
  sub_bp <- df[df$bioproject == bp, ]
  g_counts <- sort(table(sub_bp$genus), decreasing = TRUE)
  core_genera <- names(g_counts[g_counts >= 200])
  if (length(core_genera) > 40) core_genera <- core_genera[1:40]

  for (metric in c("z_lfc", "neg_log10_p")) {
    comp_mat <- matrix(0, nrow = length(core_genera), ncol = length(axes) + 1)
    colnames(comp_mat) <- c(axes, "residual")
    valid_k <- 0
    for (i in seq_along(core_genera)) {
      g_df <- sub_bp[sub_bp$genus == core_genera[i], ]
      y <- g_df[[metric]]
      if (sd(y) < 1e-8) next
      form <- as.formula(paste(metric, "~ 1 + (1|daa_method) + (1|metadata_condition) + (1|reference_db) + (1|denoiser) + (1|qc_profile) + (1|env_tag) + (1|prevalence)"))
      fit <- suppressMessages(suppressWarnings(tryCatch(lmer(form, data = g_df, REML = TRUE), error = function(e) NULL)))
      if (is.null(fit)) next
      vc <- as.data.frame(VarCorr(fit))
      tot_v <- sum(vc$vcov)
      if (tot_v <= 0) next
      valid_k <- valid_k + 1
      for (ax in axes) {
        v_ax <- vc$vcov[vc$grp == ax]
        comp_mat[valid_k, ax] <- if (length(v_ax) > 0) v_ax[1] / tot_v else 0.0
      }
      v_res <- vc$vcov[vc$grp == "Residual"]
      comp_mat[valid_k, "residual"] <- if (length(v_res) > 0) v_res[1] / tot_v else 0.0
    }
    means <- colMeans(comp_mat[1:valid_k, , drop = FALSE]) * 100.0
    for (nm in colnames(comp_mat)) {
      out_rows[[length(out_rows) + 1]] <- data.frame(
        bioproject = bp,
        metric = metric,
        n_core_genera = valid_k,
        axis = nm,
        reml_var_pct = round(means[[nm]], 4),
        stringsAsFactors = FALSE
      )
    }
  }
}
res_df <- do.call(rbind, out_rows)
write.csv(res_df, file = out_csv, row.names = FALSE, quote = FALSE)
cat(sprintf("[REML VCA] Wrote %d rows -> %s\n", nrow(res_df), out_csv))
"""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".R", delete=False, encoding="utf-8") as tf:
        tf.write(r_script)
        r_tmp = Path(tf.name)
    try:
        env = os.environ.copy()
        env["MAMBA_ROOT_PREFIX"] = str(mamba_root)
        env_bin = mamba_root / "envs" / "daa-stats" / "bin"
        env["PATH"] = f"{env_bin}:{env.get('PATH', '')}"
        rscript_bin = env_bin / "Rscript"
        base_cmd = [str(rscript_bin)] if rscript_bin.exists() else ["micromamba", "run", "-n", "daa-stats", "Rscript"]
        cmd = base_cmd + [
            str(r_tmp),
            str(DAA_DIR / "daa_all_results.tsv.gz"),
            str(DAA_DIR / "reml_variance_components.csv"),
        ]
        res = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"REML VCA failed:\n{res.stdout}\n{res.stderr}")
        print(res.stdout.strip())
    finally:
        r_tmp.unlink(missing_ok=True)


def run_betadisper_audit(mamba_root: Path = DEFAULT_MAMBA_ROOT) -> None:
    """Compute PERMDISP (vegan::betadisper + permutest) across all 48 tables and sensitivity regimes."""
    r_script = r"""
suppressPackageStartupMessages({
  library(vegan)
})
args <- commandArgs(trailingOnly = TRUE)
project_root <- args[1]
index_csv <- args[2]
out_csv <- args[3]

idx <- read.csv(index_csv, stringsAsFactors = FALSE)
eb_meta <- read.delim(file.path(project_root, "data/tier2_metadata/PRJEB34168/metadata_M2_confounder_adjusted.tsv"),
                      sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
rownames(eb_meta) <- eb_meta$`sample-id`
na_meta <- read.delim(file.path(project_root, "data/tier2_metadata/PRJNA642975/metadata_M2_with_seqbatch.tsv"),
                      sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
rownames(na_meta) <- na_meta$`sample-id`

eval_regime <- function(mat_full, sub_meta, group_vec, bioproject, cid, regime_name) {
  cid_s <- intersect(colnames(mat_full), rownames(sub_meta))
  m <- mat_full[, cid_s, drop = FALSE]
  grp <- factor(group_vec[match(cid_s, rownames(sub_meta))])
  m <- m[rowSums(m) > 0, , drop = FALSE]
  keep_s <- colSums(m) > 0
  m <- m[, keep_s, drop = FALSE]
  grp <- droplevels(grp[keep_s])

  rel <- sweep(t(m), 1, colSums(m), "/")
  d_bc <- vegdist(rel, method = "bray")
  lp <- log(m + 0.5)
  clr <- t(sweep(lp, 2, colMeans(lp), "-"))
  d_ait <- dist(clr, method = "euclidean")

  res_list <- list()
  for (dist_nm in c("bray_curtis", "aitchison")) {
    d_obj <- if (dist_nm == "bray_curtis") d_bc else d_ait
    set.seed(42)
    bd <- betadisper(d_obj, grp)
    pt <- permutest(bd, permutations = 999)
    means <- tapply(bd$distances, grp, mean)
    lvls <- names(means)
    res_list[[length(res_list) + 1]] <- data.frame(
      bioproject = bioproject,
      condition_id = cid,
      regime = regime_name,
      distance = dist_nm,
      n_samples = length(grp),
      group1 = lvls[1],
      group1_n = sum(grp == lvls[1]),
      group1_mean_dist = round(as.numeric(means[1]), 4),
      group2 = lvls[2],
      group2_n = sum(grp == lvls[2]),
      group2_mean_dist = round(as.numeric(means[2]), 4),
      f_stat = round(as.numeric(pt$tab$F[1]), 4),
      p_value = round(as.numeric(pt$tab$`Pr(>F)`[1]), 4),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, res_list)
}

rows <- list()
for (i in seq_len(nrow(idx))) {
  bp <- idx$bioproject[i]
  cid <- idx$condition_id[i]
  gdf <- read.delim(file.path(project_root, idx$genus_tsv[i]), sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  meta_cols <- intersect(c("canonical_genus", "raw_genus", "phylum"), colnames(gdf))
  scols <- setdiff(colnames(gdf), meta_cols)
  mat <- as.matrix(gdf[, scols, drop = FALSE])
  storage.mode(mat) <- "integer"
  rownames(mat) <- gdf[[1]]

  if (bp == "PRJEB34168") {
    rows[[length(rows) + 1]] <- eval_regime(mat, eb_meta, eb_meta$disease_group, bp, cid, "PRJEB34168_full")
    cc_mask <- tolower(as.character(eb_meta$complete_case_all_confounders)) == "true"
    eb_cc <- eb_meta[cc_mask, , drop = FALSE]
    rows[[length(rows) + 1]] <- eval_regime(mat, eb_cc, eb_cc$disease_group, bp, cid, "PRJEB34168_CC")
  } else {
    rows[[length(rows) + 1]] <- eval_regime(mat, na_meta, na_meta$disease_group, bp, cid, "PRJNA642975_full")
    m250 <- na_meta[na_meta$fastq_read_len_batch == "long_250", , drop = FALSE]
    rows[[length(rows) + 1]] <- eval_regime(mat, m250, m250$disease_group, bp, cid, "PRJNA642975_250bp_only")
    masd <- na_meta[na_meta$disease_group == "ASD", , drop = FALSE]
    rows[[length(rows) + 1]] <- eval_regime(mat, masd, masd$fastq_read_len_batch, bp, cid, "PRJNA642975_ASD_batch")
    m19 <- na_meta[na_meta$disease_group == "ASD" & as.character(na_meta$collection_year) == "2019", , drop = FALSE]
    rows[[length(rows) + 1]] <- eval_regime(mat, m19, m19$fastq_read_len_batch, bp, cid, "PRJNA642975_ASD_2019_batch")
    msy <- na_meta[na_meta$disease_group == "ASD" & na_meta$fastq_read_len_batch == "short_184_190", , drop = FALSE]
    rows[[length(rows) + 1]] <- eval_regime(mat, msy, paste0("Y", msy$collection_year), bp, cid, "PRJNA642975_ASD_short_year")
  }
}

out_df <- do.call(rbind, rows)
write.csv(out_df, file = out_csv, row.names = FALSE, quote = FALSE)
cat(sprintf("[BETADISPER] Wrote %d PERMDISP rows -> %s\n", nrow(out_df), out_csv))
"""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".R", delete=False, encoding="utf-8") as tf:
        tf.write(r_script)
        r_tmp = Path(tf.name)
    try:
        env = os.environ.copy()
        env["MAMBA_ROOT_PREFIX"] = str(mamba_root)
        env_bin = mamba_root / "envs" / "daa-stats" / "bin"
        env["PATH"] = f"{env_bin}:{env.get('PATH', '')}"
        rscript_bin = env_bin / "Rscript"
        base_cmd = [str(rscript_bin)] if rscript_bin.exists() else ["micromamba", "run", "-n", "daa-stats", "Rscript"]
        cmd = base_cmd + [
            str(r_tmp),
            str(PROJECT_ROOT),
            str(INDEX_CSV),
            str(DAA_DIR / "betadisper_all_results.csv"),
        ]
        res = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"betadisper failed:\n{res.stdout}\n{res.stderr}")
        print(res.stdout.strip())
    finally:
        r_tmp.unlink(missing_ok=True)


def run_taxon_dropout_and_tier1_cluster_audits() -> None:
    """Export taxon-level NA/censoring dropout audit and Tier 1 BioProject-clustered sensitivity."""
    # 1. Taxon-level NA dropout audit across all 1,440 DAA specifications
    by_key = defaultdict(lambda: {"total_rows": 0, "na_lfc": 0, "na_p": 0, "p_floor_1e16": 0, "spec_valid": defaultdict(int)})
    with gzip.open(DAA_DIR / "daa_all_results.tsv.gz", "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = (r["bioproject"], r["daa_method"], r["metadata_condition"])
            st = by_key[k]
            st["total_rows"] += 1
            lfc_s = str(r.get("lfc", "")).strip().lower()
            p_s = str(r.get("p_value", "")).strip().lower()
            lfc_ok = lfc_s not in {"", "na", "nan", "inf", "-inf"}
            p_ok = p_s not in {"", "na", "nan", "inf", "-inf"}
            if not lfc_ok:
                st["na_lfc"] += 1
            if not p_ok:
                st["na_p"] += 1
            if lfc_ok and p_ok:
                st["spec_valid"][r["spec_id"]] += 1
                try:
                    if float(p_s) <= 1e-16:
                        st["p_floor_1e16"] += 1
                except ValueError:
                    pass

    dropout_rows = []
    for (bp, meth, mc), st in sorted(by_key.items()):
        tot = max(st["total_rows"], 1)
        valid_counts = list(st["spec_valid"].values())
        dropout_rows.append(
            {
                "bioproject": bp,
                "daa_method": meth,
                "metadata_condition": mc,
                "total_taxon_rows": st["total_rows"],
                "na_lfc_rows": st["na_lfc"],
                "na_lfc_pct": round(100.0 * st["na_lfc"] / tot, 3),
                "na_p_rows": st["na_p"],
                "na_p_pct": round(100.0 * st["na_p"] / tot, 3),
                "p_floor_1e16_rows": st["p_floor_1e16"],
                "p_floor_1e16_pct": round(100.0 * st["p_floor_1e16"] / tot, 3),
                "median_valid_genera_per_spec": round(statistics.median(valid_counts), 1) if valid_counts else 0.0,
            }
        )
    with (DAA_DIR / "taxon_dropout_audit.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(dropout_rows[0].keys()))
        w.writeheader()
        w.writerows(dropout_rows)
    print(f"[AUDIT] Wrote {len(dropout_rows)} rows -> {DAA_DIR / 'taxon_dropout_audit.csv'}")

    # 2. Tier 1 BioProject-equal-weighted (cluster-adjusted) sensitivity audit
    import pandas as pd

    t1_path = PROJECT_ROOT / "data" / "tier1_metadata" / "tier1_samples.tsv"
    t1 = pd.read_csv(t1_path, sep="\t", low_memory=False)
    bp_counts = t1["study_accession"].value_counts()

    # Use same 12 MIxS-MIMS proxy fields and pseudo-missing checks via 02_audit_metadata
    audit_spec = importlib.util.spec_from_file_location(
        "audit_metadata", str(PROJECT_ROOT / "scripts" / "02_audit_metadata.py")
    )
    audit_mod = importlib.util.module_from_spec(audit_spec)
    audit_spec.loader.exec_module(audit_mod)

    # Compute exact BioProject-equal-weighted MIxS-12 compliance across all 407 BioProjects
    t1_records = t1.astype(object).fillna("").to_dict("records")
    is_pm = audit_mod.is_pseudo_missing
    mixs_12_getters = {
        "collection_date": lambda r: r.get("collection_date", ""),
        "geo_loc_name": lambda r: r.get("country", ""),
        "lat_lon": lambda r: f"{r.get('lat', '')} {r.get('lon', '')}".strip()
        if (not is_pm(r.get("lat")) and not is_pm(r.get("lon")))
        else (r.get("lat", "") or r.get("lon", "")),
        "env_broad_scale": lambda r: r.get("environment_biome", ""),
        "env_local_scale": lambda r: r.get("environment_feature", ""),
        "env_medium": lambda r: r.get("environment_material", ""),
        "host": lambda r: r.get("host", ""),
        "host_sex": lambda r: r.get("host_sex", ""),
        "host_body_site": lambda r: r.get("host_body_site", ""),
        "host_status_or_disease": lambda r: (
            r.get("disease") if not is_pm(r.get("disease")) else r.get("host_status", "")
        ),
        "instrument_platform": lambda r: r.get("instrument_platform", ""),
        "library_strategy": lambda r: r.get("library_strategy", ""),
    }
    by_bp_recs = defaultdict(list)
    for rec in t1_records:
        by_bp_recs[rec.get("study_accession", "")].append(rec)

    per_field_bp_lists = defaultdict(list)
    bp_mean_list = []
    for bp_id, recs in by_bp_recs.items():
        if not bp_id or not recs:
            continue
        f_vals = []
        for fnm, getter in mixs_12_getters.items():
            rate = 100.0 * sum(1 for r in recs if not is_pm(getter(r))) / float(len(recs))
            per_field_bp_lists[fnm].append(rate)
            f_vals.append(rate)
        bp_mean_list.append(statistics.mean(f_vals))

    per_field_bp_rates = {fnm: round(statistics.mean(vals), 2) for fnm, vals in per_field_bp_lists.items()}
    overall_bp_mean = round(statistics.mean(bp_mean_list), 2) if bp_mean_list else None

    xml_data = json.loads((PROJECT_ROOT / "results" / "tier1_biosample_xml_audit.json").read_text(encoding="utf-8"))
    xdf = pd.DataFrame(xml_data["samples"])
    h_xml = xdf[xdf["cohort_group"].isin(["human_gut", "human_non_gut"])]
    h_bp_dis = h_xml.groupby("study_accession")["disease_state"].value_counts(normalize=True).unstack(fill_value=0) * 100.0
    h_bp_sex = h_xml.groupby("study_accession")["sex_state"].value_counts(normalize=True).unstack(fill_value=0) * 100.0

    cluster_payload = {
        "tier1_total_samples": int(len(t1)),
        "tier1_unique_bioprojects": int(len(bp_counts)),
        "tier1_median_samples_per_bioproject": float(bp_counts.median()),
        "tier1_max_samples_per_bioproject": int(bp_counts.max()),
        "tier1_top10_bioproject_share_pct": round(100.0 * float(bp_counts.head(10).sum()) / len(t1), 2),
        "tier1_bioproject_equal_weighted": {
            "mean_mixs12_valid_pct": overall_bp_mean,
            "by_field_valid_pct": per_field_bp_rates,
        },
        "xml_human_total_samples": int(len(h_xml)),
        "xml_human_unique_bioprojects": int(h_xml["study_accession"].nunique()),
        "xml_human_top10_bioproject_share_pct": round(
            100.0 * float(h_xml["study_accession"].value_counts().head(10).sum()) / len(h_xml), 2
        ),
        "xml_human_bioproject_equal_weighted": {
            "disease_pct": {k: round(float(v), 2) for k, v in h_bp_dis.mean().to_dict().items()},
            "sex_pct": {k: round(float(v), 2) for k, v in h_bp_sex.mean().to_dict().items()},
        },
    }
    out_cl = PROJECT_ROOT / "results" / "tier1_cluster_sensitivity.json"
    out_cl.write_text(json.dumps(cluster_payload, indent=2), encoding="utf-8")
    print(f"[AUDIT] Wrote Tier 1 cluster sensitivity -> {out_cl}")


def _bh_adjust(p_vals: List[float]) -> List[float]:
    """Exact Benjamini-Hochberg FDR adjustment identical to R stats::p.adjust(..., method='BH')."""
    m = len(p_vals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: p_vals[i])
    q_vals = [1.0] * m
    running_min = 1.0
    for rank_rev in range(m, 0, -1):
        idx = order[rank_rev - 1]
        val = min(1.0, p_vals[idx] * (m / float(rank_rev)))
        if val < running_min:
            running_min = val
        q_vals[idx] = running_min
    return q_vals


def fix_ancombc2_fdr_in_caches() -> None:
    """Mask ANCOM-BC2 NA-LFC sentinel p=1.0 rows to NA and recompute exact valid-only BH-FDR across all caches."""
    total_files = 0
    total_masked = 0
    for cache_root in (MAIN_CACHE_DIR, SENS_CACHE_DIR):
        if not cache_root.exists():
            continue
        for tsv_path in sorted(cache_root.glob("*_daa.tsv")):
            with tsv_path.open("r", encoding="utf-8") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                fieldnames = list(reader.fieldnames or [])
                rows = list(reader)
            if not rows:
                continue

            # Group ANCOM-BC2 row indices by prevalence threshold
            by_prev: Dict[str, List[int]] = defaultdict(list)
            for idx, r in enumerate(rows):
                if r.get("method") == "ANCOM-BC2":
                    by_prev[str(r.get("prevalence", ""))].append(idx)

            changed = False
            for prev_key, indices in by_prev.items():
                valid_indices: List[int] = []
                valid_ps: List[float] = []
                for idx in indices:
                    r = rows[idx]
                    lfc_s = str(r.get("lfc", "")).strip().lower()
                    if lfc_s in {"", "na", "nan", "inf", "-inf"}:
                        if r.get("p_value") != "NA" or r.get("q_value") != "NA" or r.get("stat") != "NA":
                            r["stat"] = "NA"
                            r["p_value"] = "NA"
                            r["q_value"] = "NA"
                            total_masked += 1
                            changed = True
                    else:
                        p_s = str(r.get("p_value", "")).strip().lower()
                        if p_s not in {"", "na", "nan", "inf", "-inf"}:
                            valid_indices.append(idx)
                            valid_ps.append(float(p_s))
                if valid_indices:
                    new_qs = _bh_adjust(valid_ps)
                    for idx, qv in zip(valid_indices, new_qs):
                        q_str = f"{qv:.15g}"
                        if rows[idx].get("q_value") != q_str:
                            rows[idx]["q_value"] = q_str
                            changed = True
            if changed:
                with tsv_path.open("w", encoding="utf-8", newline="") as fh:
                    writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
                    writer.writeheader()
                    writer.writerows(rows)
                total_files += 1
    print(f"[B1 ANCOM-BC2 FDR FIX] Updated {total_files} cache files; masked {total_masked} NA-LFC sentinel rows to NA before BH-FDR.")


def run_reml_singularity_diagnostic(mamba_root: Path = DEFAULT_MAMBA_ROOT) -> None:
    """Log reproducible Phase 9A lme4::lmer REML singularity & Shapiro-Wilk diagnostics to JSON."""
    r_script = r"""
suppressPackageStartupMessages({
  library(lme4)
})
args <- commandArgs(trailingOnly = TRUE)
in_gz <- args[1]
out_json <- args[2]

df <- read.delim(gzfile(in_gz), sep = "\t", stringsAsFactors = FALSE)
df <- df[!is.na(df$lfc) & !is.na(df$p_value) & is.finite(df$lfc) & is.finite(df$p_value), ]
df$neg_log10_p <- -log10(pmax(df$p_value, 1e-16))
spec_means <- tapply(df$lfc, df$spec_id, mean)
spec_sds <- tapply(df$lfc, df$spec_id, sd)
spec_sds[is.na(spec_sds) | spec_sds < 1e-8] <- 1.0
df$z_lfc <- (df$lfc - spec_means[df$spec_id]) / spec_sds[df$spec_id]

axes <- c("daa_method", "metadata_condition", "reference_db", "denoiser", "qc_profile", "env_tag", "prevalence")
for (ax in axes) df[[ax]] <- as.factor(df[[ax]])

run_block <- function(metric_pair) {
  tot_fits <- 0L; tot_sing <- 0L; tot_opt <- 0L; tot_sw <- 0L
  entries <- list()
  for (bp in c("PRJEB34168", "PRJNA642975")) {
    sub_bp <- df[df$bioproject == bp, ]
    g_counts <- sort(table(sub_bp$genus), decreasing = TRUE)
    core_genera <- names(g_counts[g_counts >= 200])
    if (length(core_genera) > 40) core_genera <- core_genera[1:40]
    for (metric in metric_pair) {
      n_fit <- 0L; n_sing <- 0L; n_opt <- 0L; n_sw <- 0L
      zero_cnt <- setNames(rep(0L, length(axes)), axes)
      sw_ws <- numeric(0)
      for (g in core_genera) {
        g_df <- sub_bp[sub_bp$genus == g, ]
        if (sd(g_df[[metric]]) < 1e-8) next
        form <- as.formula(paste(metric, "~ 1 + (1|daa_method) + (1|metadata_condition) + (1|reference_db) + (1|denoiser) + (1|qc_profile) + (1|env_tag) + (1|prevalence)"))
        fit <- suppressMessages(suppressWarnings(tryCatch(lmer(form, data = g_df, REML = TRUE), error = function(e) NULL)))
        if (is.null(fit)) next
        n_fit <- n_fit + 1L
        if (isSingular(fit)) n_sing <- n_sing + 1L
        if (!is.null(fit@optinfo$conv$lme4$messages)) n_opt <- n_opt + 1L
        vc <- as.data.frame(VarCorr(fit))
        for (ax in axes) {
          v <- vc$vcov[vc$grp == ax]
          if (length(v) == 0 || v[1] < 1e-10) zero_cnt[ax] <- zero_cnt[ax] + 1L
        }
        sw <- shapiro.test(residuals(fit))
        sw_ws <- c(sw_ws, as.numeric(sw$statistic))
        if (sw$p.value < 0.05) n_sw <- n_sw + 1L
      }
      tot_fits <- tot_fits + n_fit
      tot_sing <- tot_sing + n_sing
      tot_opt <- tot_opt + n_opt
      tot_sw <- tot_sw + n_sw
      entries[[paste0(bp, "__", metric)]] <- list(
        bioproject = bp,
        metric = metric,
        n_fits = n_fit,
        n_singular = n_sing,
        singular_pct = round(100.0 * n_sing / max(n_fit, 1L), 2),
        n_opt_warnings = n_opt,
        n_sw_non_normal = n_sw,
        sw_non_normal_pct = round(100.0 * n_sw / max(n_fit, 1L), 2),
        median_sw_W = round(median(sw_ws), 4),
        boundary_zero_counts = as.list(zero_cnt)
      )
    }
  }
  list(
    total_fits = tot_fits,
    total_singular = tot_sing,
    total_singular_pct = round(100.0 * tot_sing / max(tot_fits, 1L), 2),
    total_opt_warnings = tot_opt,
    total_sw_non_normal = tot_sw,
    total_sw_non_normal_pct = round(100.0 * tot_sw / max(tot_fits, 1L), 2),
    by_cohort_metric = entries
  )
}

res_lfc <- run_block(c("lfc", "neg_log10_p"))
res_zlfc <- run_block(c("z_lfc", "neg_log10_p"))

# Emit clean JSON using base R serialization via jsonlite if present, else custom writer
if (requireNamespace("jsonlite", quietly = TRUE)) {
  payload <- list(
    source_file = basename(in_gz),
    lme4_version = as.character(packageVersion("lme4")),
    total_fits = res_lfc$total_fits,
    total_singular = res_lfc$total_singular,
    total_singular_pct = res_lfc$total_singular_pct,
    total_sw_non_normal_pct = res_lfc$total_sw_non_normal_pct,
    native_lfc_and_neg_log10_p = res_lfc,
    z_lfc_and_neg_log10_p = res_zlfc
  )
  writeLines(jsonlite::toJSON(payload, auto_unbox = TRUE, pretty = TRUE), out_json)
} else {
  stop("jsonlite package required to serialize REML singularity diagnostic")
}
cat(sprintf("[REML DIAG] Native lfc+neg_log10_p: %d/%d singular (%.1f%%), SW p<0.05 %.1f%% | z_lfc+neg_log10_p: %d/%d singular (%.1f%%), SW p<0.05 %.1f%%\n",
            res_lfc$total_singular, res_lfc$total_fits, res_lfc$total_singular_pct, res_lfc$total_sw_non_normal_pct,
            res_zlfc$total_singular, res_zlfc$total_fits, res_zlfc$total_singular_pct, res_zlfc$total_sw_non_normal_pct))
"""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".R", delete=False, encoding="utf-8") as tf:
        tf.write(r_script)
        r_tmp = Path(tf.name)
    try:
        env = os.environ.copy()
        env["MAMBA_ROOT_PREFIX"] = str(mamba_root)
        env_bin = mamba_root / "envs" / "daa-stats" / "bin"
        env["PATH"] = f"{env_bin}:{env.get('PATH', '')}"
        rscript_bin = env_bin / "Rscript"
        base_cmd = [str(rscript_bin)] if rscript_bin.exists() else ["micromamba", "run", "-n", "daa-stats", "Rscript"]
        out_json = DAA_DIR / "reml_singularity_diagnostic.json"
        cmd = base_cmd + [str(r_tmp), str(DAA_DIR / "daa_all_results.tsv.gz"), str(out_json)]
        res = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"REML singularity diagnostic failed:\n{res.stdout}\n{res.stderr}")
        print(res.stdout.strip())
        # Remove stale pre-Phase-9A reml_variance_components.csv once diagnostic is logged
        stale_reml = DAA_DIR / "reml_variance_components.csv"
        if stale_reml.exists():
            stale_reml.unlink()
            print(f"[CLEANUP] Removed stale pre-Phase-9A {stale_reml.name}")
    finally:
        r_tmp.unlink(missing_ok=True)


def compute_tier1_temporal_stratification() -> Dict:
    """Stratify all 8,783 Tier 1 BioSamples by collection_year and first_public release era.

    Separates sample-level, BioProject-weighted, and Shared-8 universal non-host MIxS
    compliance across MIxS milestones (<=2011 MIxS 1.0, 2012-2017 MIxS 1-4, 2018-2021
    MIxS 5.0, 2022-2026 MIxS 6.0) to test whether human-vs-environmental shortfalls
    reflect archival era confounding.
    """
    import re as _re
    from decimal import Decimal, ROUND_HALF_UP

    def _hu(v: float, d: int = 2) -> float:
        q = Decimal("10") ** (-d)
        return float(Decimal(str(float(v))).quantize(q, rounding=ROUND_HALF_UP))

    def _extract_yr(val: str) -> Optional[int]:
        if not val:
            return None
        m = _re.search(r"(19|20)\d{2}", str(val))
        if not m:
            return None
        y = int(m.group(0))
        return y if 1990 <= y <= 2026 else None

    spec = importlib.util.spec_from_file_location(
        "audit_metadata_temporal", str(PROJECT_ROOT / "scripts" / "02_audit_metadata.py")
    )
    aud_mod = importlib.util.module_from_spec(spec)
    sys.modules["audit_metadata_temporal"] = aud_mod
    spec.loader.exec_module(aud_mod)
    tier1_tsv = PROJECT_ROOT / "data" / "tier1_metadata" / "tier1_samples.tsv"
    with tier1_tsv.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    core_8 = [
        "instrument_platform",
        "library_strategy",
        "collection_date",
        "geo_loc_name",
        "env_medium",
        "lat_lon",
        "env_local_scale",
        "env_broad_scale",
    ]

    def _summarize_group(sub: List[Dict]) -> Dict:
        if not sub:
            return {
                "n_samples": 0,
                "n_bioprojects": 0,
                "sample_mixs12_valid_pct": None,
                "bioproject_weighted_mixs12_pct": None,
                "shared8_universal_pct": None,
                "host_sex_valid_pct": None,
                "host_status_or_disease_valid_pct": None,
            }
        s = aud_mod.audit_tier1_records(sub)["mixs_12_compliance"]
        m12_vals = [v["valid_pct"] for v in s.values() if isinstance(v, dict) and "valid_pct" in v]
        m8_vals = [s[k]["valid_pct"] for k in core_8]
        by_bp: Dict[str, List[Dict]] = defaultdict(list)
        for r in sub:
            by_bp[r["study_accession"]].append(r)
        bp_means = []
        for b_rows in by_bp.values():
            bs = aud_mod.audit_tier1_records(b_rows)["mixs_12_compliance"]
            bvals = [v["valid_pct"] for v in bs.values() if isinstance(v, dict) and "valid_pct" in v]
            bp_means.append(sum(bvals) / len(bvals))
        return {
            "n_samples": len(sub),
            "n_bioprojects": len(by_bp),
            "sample_mixs12_valid_pct": _hu(sum(m12_vals) / len(m12_vals)),
            "bioproject_weighted_mixs12_pct": _hu(sum(bp_means) / len(bp_means)),
            "shared8_universal_pct": _hu(sum(m8_vals) / len(m8_vals)),
            "host_sex_valid_pct": _hu(s["host_sex"]["valid_pct"]),
            "host_status_or_disease_valid_pct": _hu(s["host_status_or_disease"]["valid_pct"]),
        }

    def _year_summary(field: str) -> Dict:
        out = {}
        for coh in ("human_gut", "human_non_gut", "soil", "aquatic"):
            c_rows = [r for r in rows if r["cohort_group"] == coh]
            ys = sorted(y for r in c_rows if (y := _extract_yr(r.get(field, ""))) is not None)
            out[coh] = {
                "n_dated": len(ys),
                "n_total": len(c_rows),
                "dated_pct": _hu(100.0 * len(ys) / max(len(c_rows), 1), 1),
                "min": ys[0] if ys else None,
                "q25": ys[len(ys) // 4] if ys else None,
                "median": int(statistics.median(ys)) if ys else None,
                "q75": ys[(3 * len(ys)) // 4] if ys else None,
                "max": ys[-1] if ys else None,
            }
        return out

    def _era_bucket(yr: Optional[int]) -> str:
        if yr is None:
            return "missing_date"
        if yr <= 2011:
            return "<=2011_pre_MIxS1"
        if yr <= 2017:
            return "2012-2017_MIxS1-4"
        if yr <= 2021:
            return "2018-2021_MIxS5"
        return "2022-2026_MIxS6"

    fp_eras_order = ["2014-2017_MIxS1-4", "2018-2021_MIxS5", "2022-2026_MIxS6"]
    by_fp: Dict[str, Dict] = {}
    shared8_fp: Dict[str, Dict] = {}
    csv_rows: List[Dict] = []

    for era_key, lo, hi in [
        ("2014-2017_MIxS1-4", 2014, 2017),
        ("2018-2021_MIxS5", 2018, 2021),
        ("2022-2026_MIxS6", 2022, 2026),
    ]:
        sub = [r for r in rows if lo <= (_extract_yr(r.get("first_public", "")) or 0) <= hi]
        hum = [r for r in sub if r["cohort_group"].startswith("human")]
        env = [r for r in sub if not r["cohort_group"].startswith("human")]
        h_sum = _summarize_group(hum)
        e_sum = _summarize_group(env)
        by_fp[era_key] = {
            "human": h_sum,
            "environmental": e_sum,
            "env_minus_human_sample_pp": _hu(e_sum["sample_mixs12_valid_pct"] - h_sum["sample_mixs12_valid_pct"]),
            "env_minus_human_bp_weighted_pp": _hu(
                e_sum["bioproject_weighted_mixs12_pct"] - h_sum["bioproject_weighted_mixs12_pct"]
            ),
            "by_cohort": {
                coh: _summarize_group([r for r in sub if r["cohort_group"] == coh])
                for coh in ("human_gut", "human_non_gut", "soil", "aquatic")
            },
        }
        shared8_fp[era_key] = {
            "human_shared8_pct": h_sum["shared8_universal_pct"],
            "environmental_shared8_pct": e_sum["shared8_universal_pct"],
            "env_minus_human_pp": _hu(e_sum["shared8_universal_pct"] - h_sum["shared8_universal_pct"]),
        }
        for grp_name, g_sum in (("human", h_sum), ("environmental", e_sum)):
            csv_rows.append({"axis": "first_public_era", "era": era_key, "group": grp_name, **g_sum})

    all_hum = _summarize_group([r for r in rows if r["cohort_group"].startswith("human")])
    all_env = _summarize_group([r for r in rows if not r["cohort_group"].startswith("human")])
    shared8_fp["all_2014-2026"] = {
        "human_shared8_pct": all_hum["shared8_universal_pct"],
        "environmental_shared8_pct": all_env["shared8_universal_pct"],
        "env_minus_human_pp": _hu(all_env["shared8_universal_pct"] - all_hum["shared8_universal_pct"]),
    }

    by_cy: Dict[str, Dict] = {}
    for era_key in ("<=2011_pre_MIxS1", "2012-2017_MIxS1-4", "2018-2021_MIxS5", "2022-2026_MIxS6", "missing_date"):
        sub = [r for r in rows if _era_bucket(_extract_yr(r.get("collection_date", ""))) == era_key]
        hum = [r for r in sub if r["cohort_group"].startswith("human")]
        env = [r for r in sub if not r["cohort_group"].startswith("human")]
        h_sum = _summarize_group(hum)
        e_sum = _summarize_group(env)
        by_cy[era_key] = {
            "human": h_sum,
            "environmental": e_sum,
            "env_minus_human_sample_pp": _hu(e_sum["sample_mixs12_valid_pct"] - h_sum["sample_mixs12_valid_pct"]),
            "by_cohort": {
                coh: _summarize_group([r for r in sub if r["cohort_group"] == coh])
                for coh in ("human_gut", "human_non_gut", "soil", "aquatic")
            },
        }
        for grp_name, g_sum in (("human", h_sum), ("environmental", e_sum)):
            csv_rows.append({"axis": "collection_year_era", "era": era_key, "group": grp_name, **g_sum})

    # Field-level shift in human first_public 2018-2021 vs 2022-2026
    h18 = aud_mod.audit_tier1_records(
        [r for r in rows if r["cohort_group"].startswith("human") and 2018 <= (_extract_yr(r.get("first_public", "")) or 0) <= 2021]
    )["mixs_12_compliance"]
    h22 = aud_mod.audit_tier1_records(
        [r for r in rows if r["cohort_group"].startswith("human") and 2022 <= (_extract_yr(r.get("first_public", "")) or 0) <= 2026]
    )["mixs_12_compliance"]
    field_shift = {
        k: {
            "era_2018_2021_pct": _hu(h18[k]["valid_pct"]),
            "era_2022_2026_pct": _hu(h22[k]["valid_pct"]),
            "diff_pp": _hu(h22[k]["valid_pct"] - h18[k]["valid_pct"]),
        }
        for k in sorted(h18)
        if isinstance(h18[k], dict) and "valid_pct" in h18[k]
    }

    fp_years = [_extract_yr(r.get("first_public", "")) for r in rows]
    post_mixs1_n = sum(1 for y in fp_years if y is not None and y >= 2012)
    cy_pre_2011_n = sum(1 for r in rows if (_extract_yr(r.get("collection_date", "")) or 9999) <= 2011)

    payload = {
        "total_samples": len(rows),
        "first_public_min_year": min(y for y in fp_years if y is not None),
        "first_public_max_year": max(y for y in fp_years if y is not None),
        "first_public_post_mixs1_n": post_mixs1_n,
        "first_public_post_mixs1_pct": _hu(100.0 * post_mixs1_n / len(rows), 1),
        "collection_pre_or_at_2011_n": cy_pre_2011_n,
        "collection_pre_or_at_2011_pct": _hu(100.0 * cy_pre_2011_n / len(rows), 2),
        "collection_year_summary_by_cohort": _year_summary("collection_date"),
        "first_public_year_summary_by_cohort": _year_summary("first_public"),
        "by_first_public_era": by_fp,
        "by_collection_year_era": by_cy,
        "shared_8_universal_by_first_public_era": shared8_fp,
        "human_field_shift_2018_21_vs_2022_26": field_shift,
    }

    out_json = PROJECT_ROOT / "results" / "tier1_temporal_stratification.json"
    out_csv = PROJECT_ROOT / "results" / "tier1_temporal_stratification.csv"
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)
    print(f"[TEMPORAL AUDIT] Wrote {out_json.name} and {out_csv.name} ({len(csv_rows)} rows)")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--skip-main", action="store_true")
    parser.add_argument("--skip-sensitivity", action="store_true")
    parser.add_argument("--skip-betadisper", action="store_true")
    parser.add_argument("--skip-audits", action="store_true")
    parser.add_argument("--fix-ancombc2-fdr", action="store_true", help="Fix B1 ANCOM-BC2 NA-LFC BH-FDR across caches & rebuild")
    parser.add_argument("--reml-diag", action="store_true", help="Run reproducible Phase 9A REML singularity diagnostic")
    parser.add_argument("--temporal-audit", action="store_true", help="Run Tier 1 MIxS-12 temporal stratification audit")
    parser.add_argument("--run-reml", action="store_true", help="Optional legacy REML VCA (singular on 2-level axes)")
    parser.add_argument(
        "--refresh-phase9a",
        action="store_true",
        help="Invalidate ONLY M2_adjusted and CC_adjusted caches affected by categorical collection_year fixes",
    )
    args = parser.parse_args()

    if args.fix_ancombc2_fdr:
        fix_ancombc2_fdr_in_caches()

    if args.refresh_phase9a:
        removed = 0
        for pat in ("PRJEB34168_*_M2_adjusted_*", "PRJNA642975_*_M2_adjusted_*"):
            for p in MAIN_CACHE_DIR.glob(pat):
                p.unlink(missing_ok=True)
                removed += 1
        for p in SENS_CACHE_DIR.glob("PRJEB34168_*_CC_adjusted_*"):
            p.unlink(missing_ok=True)
            removed += 1
        print(f"[PHASE 9A REFRESH] Cleared {removed} affected M2/CC_adjusted cache files (preserved M0/M1/250bp/CC_unadjusted).")

    if not args.skip_main:
        update_main_1440_grid(workers=args.workers)
    if not args.skip_sensitivity:
        run_sensitivity_experiments(workers=args.workers)
    if not args.skip_betadisper:
        run_betadisper_audit()
    if not args.skip_audits:
        run_taxon_dropout_and_tier1_cluster_audits()
    if args.temporal_audit:
        compute_tier1_temporal_stratification()
    if args.reml_diag:
        run_reml_singularity_diagnostic()
    if args.run_reml:
        run_reml_vca()


if __name__ == "__main__":
    main()
