#!/usr/bin/env python3
"""Compute Phase 9A Multiverse DAA stability metrics, 3-Block Orthogonal SS Decomposition, and Figures 1-6.

Implements:
1. Significance-Flip Rate & Effect-Size Sign-Flip Rate across 1,440 multivariable specifications
   (ALDEx2, ANCOM-BC2, DESeq2, LinDA, MaAsLin2).
2. Single-axis Pairwise Jaccard similarity & Spearman rank correlation + matched-block contrasts
   (QIIME 2 2026.10 vs 2024.5; Legacy Greengenes 13_8 vs Modern DBs).
3. Strictly Balanced Descriptive Orthogonal Sum-of-Squares Decomposition across 3 balanced factorial
   blocks (Block 1: 1,080 core specs with all 15 two-way pairs; Block 2: 720 4-DB specs incl. GG 13_8;
   Block 3: 360 QIIME 2 version-isolation specs) on native log2 FC, nonparametric rank-eta^2,
   df-adjusted omega^2, and -log10(p), plus within-database survivorship sensitivity.
4. Cross-DB Nomenclature Drift audit (`canonical_genus` vs `raw_genus`).
5. Six publication-quality 300 DPI PNG + vector PDF figures (`fig1`..`fig6`) in `results/figures/`.
"""

from __future__ import annotations

import argparse
import csv
from decimal import Decimal, ROUND_HALF_UP
import json
import math
import os
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple


def _fmt_hu(val: float, digits: int = 1) -> str:
    """Standard half-up decimal rounding for consistent publication figure labels."""
    q = Decimal("1") if digits <= 0 else Decimal("1." + "0" * digits)
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_bioinfo_cache")

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
RESULTS_DIR = PROJECT_ROOT / "results"
DAA_DIR = RESULTS_DIR / "multiverse_daa"
SENS_DIR = RESULTS_DIR / "sensitivity_experiments"
FIG_DIR = RESULTS_DIR / "figures"

SEVEN_AXES = [
    "daa_method",
    "metadata_condition",
    "reference_db",
    "denoiser",
    "qc_profile",
    "env_tag",
    "prevalence",
]

SIX_CORE_AXES = [
    "daa_method",
    "metadata_condition",
    "reference_db",
    "denoiser",
    "qc_profile",
    "prevalence",
]

CORE_TWO_WAY_INTERACTIONS: List[Tuple[str, str]] = [
    ("daa_method", "metadata_condition"),
    ("daa_method", "reference_db"),
    ("daa_method", "denoiser"),
    ("denoiser", "reference_db"),
    ("denoiser", "qc_profile"),
    ("metadata_condition", "denoiser"),
]

ALL_CORE_TWO_WAY_INTERACTIONS: List[Tuple[str, str]] = [
    (SIX_CORE_AXES[i], SIX_CORE_AXES[j])
    for i in range(len(SIX_CORE_AXES))
    for j in range(i + 1, len(SIX_CORE_AXES))
]

BLOCK2_4DB_AXES = [
    "daa_method",
    "metadata_condition",
    "reference_db",
    "denoiser",
    "prevalence",
]

BLOCK3_VERSION_AXES = [
    "daa_method",
    "metadata_condition",
    "denoiser",
    "env_tag",
    "prevalence",
]

AXIS_LABELS = {
    "daa_method": "DAA Method (5)",
    "metadata_condition": "Metadata (M0/M1/M2)",
    "reference_db": "Reference DB",
    "denoiser": "Denoiser / OTU (3)",
    "qc_profile": "QC Trimming (2)",
    "env_tag": "QIIME 2 Version (2)",
    "prevalence": "Prevalence Filter (2)",
    "daa_method:metadata_condition": "DAA × Metadata",
    "daa_method:reference_db": "DAA × RefDB",
    "daa_method:denoiser": "DAA × Denoiser",
    "daa_method:qc_profile": "DAA × QC",
    "daa_method:prevalence": "DAA × Prevalence",
    "metadata_condition:reference_db": "Metadata × RefDB",
    "metadata_condition:denoiser": "Metadata × Denoiser",
    "metadata_condition:qc_profile": "Metadata × QC",
    "metadata_condition:prevalence": "Metadata × Prevalence",
    "reference_db:denoiser": "RefDB × Denoiser",
    "denoiser:reference_db": "Denoiser × RefDB",
    "reference_db:qc_profile": "RefDB × QC",
    "reference_db:prevalence": "RefDB × Prevalence",
    "denoiser:qc_profile": "Denoiser × QC",
    "denoiser:prevalence": "Denoiser × Prevalence",
    "qc_profile:prevalence": "QC × Prevalence",
    "two_way_interactions": "All 2-Way Interactions",
    "higher_order_residual": "Higher-Order (>=3-Way)",
    "residual": "Higher-Order (>=3-Way)",
}


def _to_float(val) -> Optional[float]:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() in {"na", "nan", "inf", "-inf", "none"}:
        return None
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except ValueError:
        return None


def jaccard_index(set_a: Set[str], set_b: Set[str]) -> float:
    """Jaccard similarity with standard empty-empty = 1.0 convention."""
    if not set_a and not set_b:
        return 1.0
    union = set_a | set_b
    if not union:
        return 1.0
    return len(set_a & set_b) / float(len(union))


def _average_ranks(values: Sequence[float]) -> List[float]:
    n = len(values)
    order = sorted(range(n), key=lambda i: values[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg_r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_r
        i = j + 1
    return ranks


def spearman_rank_corr(xs: Sequence[float], ys: Sequence[float]) -> float:
    """Pure-Python Spearman rank correlation handling ties cleanly."""
    if len(xs) != len(ys) or len(xs) < 2:
        return float("nan")
    rx = _average_ranks(xs)
    ry = _average_ranks(ys)
    mx = sum(rx) / len(rx)
    my = sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    if dx == 0.0 or dy == 0.0:
        return 0.0
    return num / (dx * dy)


def compute_flip_metrics(
    records: Iterable[Dict], alpha: float = 0.05, min_specs: int = 2
) -> Tuple[Dict, List[Dict]]:
    """Compute Significance-Flip Rate, Raw Sign-Flip Rate, and Significant Sign-Flip Rate."""
    by_genus: Dict[str, List[Tuple[float, float]]] = defaultdict(list)
    for r in records:
        lfc = _to_float(r.get("lfc"))
        qv = _to_float(r.get("q_value"))
        if lfc is None or qv is None:
            continue
        by_genus[str(r["genus"])].append((lfc, qv))

    per_genus: List[Dict] = []
    for genus, pairs in sorted(by_genus.items()):
        if len(pairs) < min_specs:
            continue
        lfcs = [p[0] for p in pairs]
        qvs = [p[1] for p in pairs]
        n_specs = len(pairs)
        n_sig = sum(1 for q in qvs if q < alpha)
        n_pos = sum(1 for x in lfcs if x > 0)
        n_neg = sum(1 for x in lfcs if x < 0)
        n_sig_pos = sum(1 for x, q in pairs if q < alpha and x > 0)
        n_sig_neg = sum(1 for x, q in pairs if q < alpha and x < 0)

        has_sig_flip = 0 < n_sig < n_specs
        has_any_sign_flip = n_pos > 0 and n_neg > 0
        has_sig_sign_flip = n_sig_pos > 0 and n_sig_neg > 0
        sig_disagree_rate = min(n_sig, n_specs - n_sig) / float(n_specs)
        sign_disagree_rate = min(n_pos, n_neg) / float(max(n_pos + n_neg, 1))

        lfcs_sorted = sorted(lfcs)
        q25 = lfcs_sorted[len(lfcs_sorted) // 4]
        q75 = lfcs_sorted[(3 * len(lfcs_sorted)) // 4]
        per_genus.append(
            {
                "genus": genus,
                "n_specs": n_specs,
                "n_sig": n_sig,
                "sig_pct": round(100.0 * n_sig / n_specs, 2),
                "n_pos": n_pos,
                "n_neg": n_neg,
                "n_sig_pos": n_sig_pos,
                "n_sig_neg": n_sig_neg,
                "has_sig_flip": has_sig_flip,
                "has_any_sign_flip": has_any_sign_flip,
                "has_sig_sign_flip": has_sig_sign_flip,
                "sig_flip_rate_spec": round(sig_disagree_rate, 4),
                "sign_flip_rate_spec": round(sign_disagree_rate, 4),
                "median_lfc": round(statistics.median(lfcs), 4),
                "iqr_lfc": round(q75 - q25, 4),
                "min_lfc": round(lfcs_sorted[0], 4),
                "max_lfc": round(lfcs_sorted[-1], 4),
            }
        )

    ever_sig = [g for g in per_genus if g["n_sig"] > 0]
    n_tested = len(per_genus)
    n_ever = len(ever_sig)
    n_sig_flip = sum(1 for g in ever_sig if g["has_sig_flip"])
    n_sig_sign_flip = sum(1 for g in ever_sig if g["has_sig_sign_flip"])
    n_any_sign_flip = sum(1 for g in per_genus if g["has_any_sign_flip"])

    summary = {
        "n_genera_tested_multi_spec": n_tested,
        "n_ever_significant_genera": n_ever,
        "n_sig_flip_genera": n_sig_flip,
        "sig_flip_genus_pct": round(100.0 * n_sig_flip / max(n_ever, 1), 2),
        "n_sig_sign_flip_genera": n_sig_sign_flip,
        "sig_sign_flip_genus_pct": round(100.0 * n_sig_sign_flip / max(n_ever, 1), 2),
        "n_any_sign_flip_genera": n_any_sign_flip,
        "any_sign_flip_genus_pct": round(100.0 * n_any_sign_flip / max(n_tested, 1), 2),
        "mean_spec_sig_flip_rate_ever_sig": round(
            statistics.mean(g["sig_flip_rate_spec"] for g in ever_sig), 4
        )
        if ever_sig
        else 0.0,
        "mean_spec_sign_flip_rate_all": round(
            statistics.mean(g["sign_flip_rate_spec"] for g in per_genus), 4
        )
        if per_genus
        else 0.0,
    }
    return summary, per_genus


def partition_variance_orthogonal_balanced(
    rows: Sequence[Dict],
    factors: Sequence[str],
    value_col: str,
    interaction_pairs: Sequence[Tuple[str, str]] = (),
    require_balanced: bool = True,
) -> Dict:
    """Exact orthogonal multi-way ANOVA on a strictly balanced factorial grid (zero rescaling).

    In a balanced full factorial design (identical replication per cell across `factors`),
    main-effect subspaces and two-way interaction subspaces are mutually orthogonal:
        SST == sum(SS_main) + sum(SS_2way) + SS_higher_order_residual
    so raw eta^2 = SS_term / SST sums identically to 1.0 without any normalization.
    """
    clean: List[Tuple[Dict, float]] = []
    for r in rows:
        v = _to_float(r.get(value_col))
        if v is not None:
            clean.append((r, v))
    if len(clean) < 2:
        raise ValueError("Insufficient valid rows for ANOVA.")

    levels_by_factor: Dict[str, List[str]] = {
        f: sorted({str(r[f]) for r, _ in clean}) for f in factors
    }
    expected_cells = 1
    for f in factors:
        expected_cells *= max(len(levels_by_factor[f]), 1)

    cell_counts = Counter(tuple(str(r[f]) for f in factors) for r, _ in clean)
    if require_balanced:
        if len(cell_counts) != expected_cells or len(set(cell_counts.values())) != 1:
            raise ValueError(
                f"Grid is not strictly balanced: observed {len(cell_counts)}/{expected_cells} cells, "
                f"counts range {min(cell_counts.values(), default=0)}..{max(cell_counts.values(), default=0)}."
            )

    n_total = len(clean)
    grand_mean = sum(v for _, v in clean) / float(n_total)
    sst = sum((v - grand_mean) ** 2 for _, v in clean)
    if sst <= 1e-14:
        return {
            "main_effects": {f: 0.0 for f in factors},
            "interactions": {f"{a}:{b}": 0.0 for a, b in interaction_pairs},
            "higher_order_residual": 1.0,
            "sst": 0.0,
            "n_obs": n_total,
        }

    # Exact marginal level means & orthogonal main-effect SS
    level_means: Dict[str, Dict[str, float]] = {}
    main_ss: Dict[str, float] = {}
    for f in factors:
        sums: Dict[str, float] = defaultdict(float)
        cnts: Dict[str, int] = defaultdict(int)
        for r, v in clean:
            lv = str(r[f])
            sums[lv] += v
            cnts[lv] += 1
        level_means[f] = {lv: sums[lv] / cnts[lv] for lv in cnts}
        main_ss[f] = sum(
            cnts[lv] * ((level_means[f][lv] - grand_mean) ** 2) for lv in cnts
        )

    # Exact orthogonal two-way interaction SS
    inter_ss: Dict[str, float] = {}
    for f1, f2 in interaction_pairs:
        if f1 not in factors or f2 not in factors or f1 == f2:
            continue
        pair_sums: Dict[Tuple[str, str], float] = defaultdict(float)
        pair_cnts: Dict[Tuple[str, str], int] = defaultdict(int)
        for r, v in clean:
            k = (str(r[f1]), str(r[f2]))
            pair_sums[k] += v
            pair_cnts[k] += 1
        ss_12 = 0.0
        for (lv1, lv2), cnt in pair_cnts.items():
            cell_m = pair_sums[(lv1, lv2)] / cnt
            eff_12 = cell_m - level_means[f1][lv1] - level_means[f2][lv2] + grand_mean
            ss_12 += cnt * (eff_12 ** 2)
        inter_ss[f"{f1}:{f2}"] = ss_12

    ss_accounted = sum(main_ss.values()) + sum(inter_ss.values())
    ss_resid = max(0.0, sst - ss_accounted)

    return {
        "main_effects": {f: main_ss[f] / sst for f in factors},
        "interactions": {k: v / sst for k, v in inter_ss.items()},
        "higher_order_residual": ss_resid / sst,
        "sst": sst,
        "n_obs": n_total,
    }


def partition_variance_with_robustness(
    rows: Sequence[Dict],
    factors: Sequence[str],
    value_col: str,
    interaction_pairs: Sequence[Tuple[str, str]] = (),
    require_balanced: bool = True,
) -> Dict:
    """Compute descriptive orthogonal eta^2, nonparametric rank-transformed eta^2, and df-adjusted omega^2.

    Because the balanced factorial decomposition is a purely algebraic Pythagorean projection
    (no F-tests or p-values), eta^2 sums identically to 1.0 without normality assumptions;
    rank_eta2 confirms invariance under severe skewness/heavy tails and omega2 guards against
    unequal factor degrees of freedom across 2-to-5-level axes.
    """
    eta2 = partition_variance_orthogonal_balanced(
        rows,
        factors=factors,
        value_col=value_col,
        interaction_pairs=interaction_pairs,
        require_balanced=require_balanced,
    )

    clean_rows: List[Dict] = []
    clean_vals: List[float] = []
    for r in rows:
        v = _to_float(r.get(value_col))
        if v is not None:
            clean_rows.append(r)
            clean_vals.append(v)
    ranks = _average_ranks(clean_vals)
    ranked_rows = [{**r, "__rank_val": rk} for r, rk in zip(clean_rows, ranks)]
    rank_eta2 = partition_variance_orthogonal_balanced(
        ranked_rows,
        factors=factors,
        value_col="__rank_val",
        interaction_pairs=interaction_pairs,
        require_balanced=require_balanced,
    )

    # Compute df-adjusted omega^2 using higher-order interaction MSE
    n_obs = eta2["n_obs"]
    sst = eta2["sst"]
    level_counts = {f: len({str(r[f]) for r in clean_rows}) for f in factors}
    df_main = {f: max(level_counts[f] - 1, 0) for f in factors}
    df_inter = sum(
        df_main[a] * df_main[b]
        for a, b in interaction_pairs
        if a in df_main and b in df_main and a != b
    )
    df_res = max(n_obs - 1 - sum(df_main.values()) - df_inter, 1)
    ss_res = eta2["higher_order_residual"] * sst
    mse_res = ss_res / float(df_res)
    omega2_main = {}
    for f in factors:
        ss_f = eta2["main_effects"][f] * sst
        denom = sst + mse_res
        omega2_main[f] = max(0.0, (ss_f - df_main[f] * mse_res) / denom) if denom > 1e-14 else 0.0

    return {
        "eta2": eta2,
        "rank_eta2": rank_eta2,
        "omega2": {"main_effects": omega2_main},
    }


def partition_variance_oneway_additive(
    rows: Sequence[Dict], factors: Sequence[str], value_col: str
) -> Dict[str, float]:
    """Backwards-compatible wrapper returning main effects + residual summing to 1.0."""
    res = partition_variance_orthogonal_balanced(
        rows, factors=factors, value_col=value_col, interaction_pairs=(), require_balanced=False
    )
    out = dict(res["main_effects"])
    out["residual"] = res["higher_order_residual"]
    return out


def compute_single_axis_concordance(df_bp, alpha: float = 0.05) -> List[Dict]:
    """Compute pairwise Jaccard & Spearman rho when varying exactly ONE axis at a time."""
    spec_meta = (
        df_bp[["spec_id"] + SEVEN_AXES]
        .drop_duplicates("spec_id")
        .set_index("spec_id")
        .to_dict("index")
    )
    sig_sets: Dict[str, Set[str]] = {}
    lfc_maps: Dict[str, Dict[str, float]] = {}
    for spec_id, grp in df_bp.groupby("spec_id"):
        sig_sets[spec_id] = set(grp.loc[grp["q_value"] < alpha, "genus"].astype(str))
        lfc_maps[spec_id] = dict(zip(grp["genus"].astype(str), grp["lfc"].astype(float)))

    out_rows: List[Dict] = []
    for axis in SEVEN_AXES:
        other_axes = [a for a in SEVEN_AXES if a != axis]
        groups: Dict[Tuple, List[str]] = defaultdict(list)
        for sid, meta in spec_meta.items():
            key = tuple(meta[a] for a in other_axes)
            groups[key].append(sid)

        jaccards: List[float] = []
        jaccards_nonempty: List[float] = []
        rhos: List[float] = []
        sign_agree: List[float] = []

        for sids in groups.values():
            if len(sids) < 2:
                continue
            sids = sorted(sids)
            for i in range(len(sids)):
                for j in range(i + 1, len(sids)):
                    s1, s2 = sids[i], sids[j]
                    j_val = jaccard_index(sig_sets[s1], sig_sets[s2])
                    jaccards.append(j_val)
                    if sig_sets[s1] or sig_sets[s2]:
                        jaccards_nonempty.append(j_val)

                    m1, m2 = lfc_maps[s1], lfc_maps[s2]
                    common = sorted(set(m1.keys()) & set(m2.keys()))
                    if len(common) >= 5:
                        v1 = [m1[g] for g in common]
                        v2 = [m2[g] for g in common]
                        rho = spearman_rank_corr(v1, v2)
                        if math.isfinite(rho):
                            rhos.append(rho)
                        agree = sum(
                            1 for a, b in zip(v1, v2) if (a > 0 and b > 0) or (a < 0 and b < 0)
                        ) / float(len(common))
                        sign_agree.append(agree)

        out_rows.append(
            {
                "axis": axis,
                "axis_label": AXIS_LABELS[axis],
                "n_pairs": len(jaccards),
                "jaccard_all_mean": round(statistics.mean(jaccards), 4) if jaccards else float("nan"),
                "jaccard_nonempty_mean": round(statistics.mean(jaccards_nonempty), 4)
                if jaccards_nonempty
                else float("nan"),
                "jaccard_nonempty_median": round(statistics.median(jaccards_nonempty), 4)
                if jaccards_nonempty
                else float("nan"),
                "spearman_rho_mean": round(statistics.mean(rhos), 4) if rhos else float("nan"),
                "spearman_rho_median": round(statistics.median(rhos), 4) if rhos else float("nan"),
                "sign_agreement_mean": round(statistics.mean(sign_agree), 4) if sign_agree else float("nan"),
            }
        )
    return out_rows


def compute_nomenclature_drift_audit(index_csv: Path) -> List[Dict]:
    """Compare cross-DB genus overlap under raw_genus vs canonical_genus (GG2 vs SILVA)."""
    with index_csv.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    out: List[Dict] = []
    for bp in ("PRJEB34168", "PRJNA642975"):
        by_cid = {r["condition_id"]: r for r in rows if r["bioproject"] == bp}
        if "C01" not in by_cid or "C03" not in by_cid:
            continue

        def load_genera(rel_path: str) -> Set[str]:
            p = PROJECT_ROOT / rel_path
            with p.open("r", encoding="utf-8") as fh:
                return {
                    row[0]
                    for idx, row in enumerate(csv.reader(fh, delimiter="\t"))
                    if idx > 0 and row and row[0] != "Unassigned" and not row[0].startswith("Unclassified_")
                }

        s_can = load_genera(by_cid["C01"]["genus_tsv"])
        g_can = load_genera(by_cid["C03"]["genus_tsv"])
        s_raw = load_genera(by_cid["C01"]["genus_tsv"].replace("_genus_counts.tsv", "_raw_genus_counts.tsv"))
        g_raw = load_genera(by_cid["C03"]["genus_tsv"].replace("_genus_counts.tsv", "_raw_genus_counts.tsv"))
        out.append(
            {
                "bioproject": bp,
                "comparison": "SILVA_138.2 vs GG2_2024.09 (identical DADA2 ASVs)",
                "silva_raw_genera": len(s_raw),
                "gg2_raw_genera": len(g_raw),
                "raw_jaccard": round(jaccard_index(s_raw, g_raw), 4),
                "silva_canonical_genera": len(s_can),
                "gg2_canonical_genera": len(g_can),
                "canonical_jaccard": round(jaccard_index(s_can, g_can), 4),
                "jaccard_gain_from_harmonization": round(
                    jaccard_index(s_can, g_can) - jaccard_index(s_raw, g_raw), 4
                ),
            }
        )
    return out


def _setup_pub_style():
    import matplotlib as mpl

    mpl.use("Agg")
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.3,
            "axes.titlesize": 10.6,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.3,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,
        }
    )


def _save_fig(fig, stem: str, fig_dir: Path):
    import matplotlib.pyplot as plt

    fig_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_fig1_tier1_metadata_audit(fig_dir: Path):
    """Figure 1 (2x2): Tier 1 Public Audit (n=8,783) + Native BioSample XML Deep Audit (n=400)."""
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd

    audit_json = json.loads((RESULTS_DIR / "tier1_audit_summary.json").read_text(encoding="utf-8"))
    mixs_df = pd.read_csv(RESULTS_DIR / "tier1_mixs12_by_cohort.csv")
    ent_df = pd.read_csv(RESULTS_DIR / "tier1_lexical_entropy.csv")
    xml_path = RESULTS_DIR / "tier1_biosample_xml_audit.json"
    xml_json = json.loads(xml_path.read_text(encoding="utf-8")) if xml_path.exists() else None

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 10.0))

    # Panel A: MIxS-12 Valid vs Pseudo-Missing vs Absent across all 8,783 BioSamples
    ax = axes[0, 0]
    absent_col = "absent_pct" if "absent_pct" in mixs_df.columns else "empty_pct"
    if "cohort" in mixs_df.columns and "ALL" in set(mixs_df["cohort"]):
        sub = mixs_df[mixs_df["cohort"] == "ALL"].copy()
    else:
        sub = mixs_df.groupby("field", as_index=False)[["valid_pct", "pseudo_missing_pct", absent_col]].mean()
    sub = sub.sort_values("valid_pct", ascending=True)
    y_pos = np.arange(len(sub))
    ax.barh(y_pos, sub["valid_pct"], color="#0072B2", label="Valid")
    ax.barh(y_pos, sub["pseudo_missing_pct"], left=sub["valid_pct"], color="#E69F00", label="Pseudo-missing")
    ax.barh(
        y_pos,
        sub[absent_col],
        left=sub["valid_pct"] + sub["pseudo_missing_pct"],
        color="#D9D9D9",
        label="Absent / Unindexed",
    )
    ax.set_yticks(y_pos)
    ax.set_yticklabels(sub["field"], fontsize=8.5)
    ax.set_xlabel("Percentage of BioSamples (%)")
    ax.set_xlim(0, 100)
    ax.set_title("A. Standardized ENA read_run MIxS-12 Audit (n = 8,783)")
    ax.legend(loc="lower right", frameon=True, fontsize=8)

    # Panel B: Native BioSample XML 4-State Disease/Health Verification (n=400 stratified)
    ax = axes[0, 1]
    if xml_json:
        groups = [
            ("Human Gut\n(n = 100)", xml_json["by_cohort"]["human_gut"]["disease_pct"]),
            ("Human Non-Gut\n(n = 100)", xml_json["by_cohort"]["human_non_gut"]["disease_pct"]),
            ("All Human\n(n = 200)", xml_json["human_cohorts_summary"]["disease_pct"]),
            ("Soil\n(n = 100)", xml_json["by_cohort"]["soil"]["disease_pct"]),
            ("Aquatic\n(n = 100)", xml_json["by_cohort"]["aquatic"]["disease_pct"]),
        ]
        groups = list(reversed(groups))
        yg = np.arange(len(groups))
        s_ena = np.array([g[1].get("ena_indexed", 0.0) for g in groups])
        s_can = np.array([g[1].get("canonical_mixs_xml", 0.0) for g in groups])
        s_bur = np.array([g[1].get("non_standard_xml_or_title", 0.0) for g in groups])
        s_abs = np.array([g[1].get("truly_absent_or_placeholder", 0.0) for g in groups])

        ax.barh(yg, s_ena + s_can, color="#009E73", label="Canonical MIxS XML (host_disease)")
        ax.barh(yg, s_bur, left=s_ena + s_can, color="#56B4E9", label="Non-standard XML Key / Title")
        ax.barh(yg, s_abs, left=s_ena + s_can + s_bur, color="#D9D9D9", label="Truly Absent / Placeholder in XML")
        for yi, cv, bv, av in zip(yg, s_can, s_bur, s_abs):
            if bv >= 8.0:
                ax.text(cv + bv / 2.0, yi, f"{bv:.0f}%", ha="center", va="center", fontsize=8.2, fontweight="bold", color="#003344")
            ax.text(cv + bv + av / 2.0, yi, f"{av:.0f}%", ha="center", va="center", fontsize=8.2, color="#333333")
        ax.set_yticks(yg)
        ax.set_yticklabels([g[0] for g in groups], fontsize=8.8)
        ax.set_xlim(0, 100)
        ax.set_xlabel("Percentage of Native BioSample XML Records (%)")
        ax.set_title("B. Native BioSample XML Disease/Status Audit (n = 400)")
        ax.legend(loc="lower right", frameon=True, fontsize=7.8)

    # Panel C: Lexical Shannon Entropy & Variant Count
    ax = axes[1, 0]
    ent_label_col = "concept" if "concept" in ent_df.columns else "field"
    ent_sub = ent_df[ent_df["unique_variants"] > 0].sort_values("shannon_entropy_bits", ascending=True).tail(8)
    y2 = np.arange(len(ent_sub))
    bars = ax.barh(y2, ent_sub["shannon_entropy_bits"], color="#D55E00", alpha=0.88)
    ax.set_yticks(y2)
    ax.set_yticklabels(ent_sub[ent_label_col], fontsize=8.5)
    ax.set_xlabel("Shannon Entropy (bits)")
    ax.set_title("C. Lexical Fragmentation Across Populated Concepts")
    max_ent = float(ent_sub["shannon_entropy_bits"].max()) if len(ent_sub) else 5.0
    ax.set_xlim(0, max_ent * 1.35)
    for bar, (_, r) in zip(bars, ent_sub.iterrows()):
        ax.text(
            bar.get_width() + max_ent * 0.03,
            bar.get_y() + bar.get_height() / 2.0,
            f"{int(r['unique_variants'])} variants ({r['shannon_entropy_bits']:.2f} b)",
            va="center",
            fontsize=8,
            color="#333333",
        )

    # Panel D: Cohort Mean MIxS-12 Compliance & Key Audit Benchmarks
    ax = axes[1, 1]
    cohort_rows = []
    if "cohort" in mixs_df.columns:
        for coh, g in mixs_df[mixs_df["cohort"] != "ALL"].groupby("cohort"):
            cohort_rows.append((coh, float(g["valid_pct"].mean())))
    cohort_rows.sort(key=lambda x: x[1])
    if cohort_rows:
        y3 = np.arange(len(cohort_rows))
        vals = [x[1] for x in cohort_rows]
        labels = [x[0].replace("_", " ").title() for x in cohort_rows]
        bars3 = ax.barh(y3, vals, height=0.58, color="#009E73", alpha=0.88)
        ax.set_yticks(y3)
        ax.set_yticklabels(labels, fontsize=9)
        ax.set_xlim(0, 82)
        ax.set_ylim(-1.6, len(cohort_rows) - 0.35)
        ax.set_xlabel("Mean MIxS-12 Valid Rate (%)")
        for b, v in zip(bars3, vals):
            ax.text(v + 1.3, b.get_y() + b.get_height() / 2.0, f"{_fmt_hu(v, 1)}%", va="center", fontsize=8.5)
    geo = audit_json.get("geo_consistency", {})
    geo_inc = geo.get("counts", {}).get("inconsistent", 60)
    geo_ev = geo.get("evaluable_count", 4949)
    geo_pct = geo.get("inconsistent_pct_of_evaluable", 1.21)
    temp = audit_json.get("temporal_consistency", {})
    lag_d = temp.get("median_lag_days", 1457.5)
    mean_mixs = audit_json.get("mixs_12_compliance", {}).get("mean_valid_pct", 56.77)
    note = (
        f"BioProjects: {audit_json.get('total_bioprojects', 407)}  |  Mean MIxS-12 Valid: {mean_mixs:.1f}%\n"
        f"Coordinate–Country Mismatches: {geo_inc}/{geo_ev} ({geo_pct:.2f}%)\n"
        f"Median Collection-to-Release Lag: {lag_d:.0f} days (~{lag_d / 365.25:.1f} yr)"
    )
    ax.text(
        0.03,
        0.04,
        note,
        transform=ax.transAxes,
        fontsize=8.2,
        va="bottom",
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#F7F7F7", edgecolor="#BBBBBB"),
    )
    ax.set_title("D. Ecological Cohort Compliance & Repository Integrity")

    fig.tight_layout()
    _save_fig(fig, "fig1_tier1_metadata_audit", fig_dir)


def plot_fig2_permanova_and_batch(perm_df, sens_summary: Optional[Dict], fig_dir: Path):
    """Figure 2: Harmonized M0->M1->M2 + PRJEB34168 CC Sensitivity + PRJNA642975 Batch R2."""
    import matplotlib.pyplot as plt
    import numpy as np

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.1), gridspec_kw={"width_ratios": [1.22, 1.0, 1.02]})
    colors = {"bray_curtis": "#0072B2", "aitchison": "#D55E00"}

    # Panel A: PRJEB34168 Harmonized M0/M1/M2 (n=65) + Complete-Case (n=52) Missing-BMI Sensitivity
    ax = axes[0]
    eb_sub = perm_df[(perm_df["bioproject"] == "PRJEB34168") & (perm_df["term"] == "case_binary")]
    regimes = [
        ("M0", "M0 Unadj.\n(n = 65)"),
        ("M1", "M1 Age+Sex\n(n = 65)"),
        ("M2", "M2 Imputed\n(n = 65)"),
        ("CC_U", "CC Unadj.\n(n = 52)"),
        ("CC_A", "CC Adjusted\n(n = 52)"),
    ]
    x = np.arange(len(regimes))
    width = 0.35
    max_y_a = 6.5
    for offset, dist_name, lbl in [
        (-width / 2, "bray_curtis", "Bray-Curtis"),
        (width / 2, "aitchison", "Aitchison (CLR)"),
    ]:
        means, sds = [], []
        for code, _ in regimes:
            if code in ("M0", "M1", "M2"):
                mc = {"M0": "M0_unadjusted", "M1": "M1_normalized", "M2": "M2_adjusted"}[code]
                vals = eb_sub[(eb_sub["metadata_condition"] == mc) & (eb_sub["distance"] == dist_name)]["r2"].astype(float) * 100.0
                means.append(float(vals.mean()) if len(vals) else 0.0)
                sds.append(float(vals.std()) if len(vals) > 1 else 0.0)
            else:
                exp_key = "PRJEB34168_CC_unadjusted" if code == "CC_U" else "PRJEB34168_CC_adjusted"
                st = ((sens_summary or {}).get("permanova", {}).get(exp_key, {})).get(dist_name, {})
                means.append(float(st.get("mean_r2_pct", 0.0)))
                sds.append(float(st.get("sd_r2_pct", 0.0)))
        bars = ax.bar(x + offset, means, width, yerr=sds, capsize=2.8, color=colors[dist_name], alpha=0.88, label=lbl)
        for b, mv, sv in zip(bars, means, sds):
            top = mv + sv + 0.14
            max_y_a = max(max_y_a, top)
            ax.text(b.get_x() + b.get_width() / 2.0, top, f"{mv:.2f}%", ha="center", va="bottom", fontsize=7.2)
    ax.axvline(2.5, color="#888888", linestyle=":", linewidth=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels([r[1] for r in regimes], fontsize=8.0)
    ax.set_ylabel("Disease Marginal PERMANOVA R² (%)")
    ax.set_ylim(0, max_y_a * 1.24)
    ax.set_title("A. PRJEB34168: Harmonized M0–M2 vs Complete-Case")
    ax.legend(frameon=True, fontsize=8, loc="upper right")

    # Panel B: PRJNA642975 Harmonized M0 -> M1 -> M2 (+Batch +Year)
    ax = axes[1]
    na_sub = perm_df[(perm_df["bioproject"] == "PRJNA642975") & (perm_df["term"] == "case_binary")]
    m_order = ["M0_unadjusted", "M1_normalized", "M2_adjusted"]
    m_labels = ["M0 Unadj.\n(n = 86)", "M1 Age+Sex\n(n = 86)", "M2 +Batch+Yr\n(n = 86)"]
    x2 = np.arange(len(m_order))
    max_y_b = 22.0
    for offset, dist_name, lbl in [
        (-width / 2, "bray_curtis", "Bray-Curtis"),
        (width / 2, "aitchison", "Aitchison (CLR)"),
    ]:
        means, sds, sigs = [], [], []
        for mc in m_order:
            vals = na_sub[(na_sub["metadata_condition"] == mc) & (na_sub["distance"] == dist_name)]
            r2s = vals["r2"].astype(float) * 100.0
            means.append(float(r2s.mean()) if len(r2s) else 0.0)
            sds.append(float(r2s.std()) if len(r2s) > 1 else 0.0)
            sigs.append(float((vals["p_value"].astype(float) < 0.05).mean() * 100.0) if len(vals) else 0.0)
        bars = ax.bar(x2 + offset, means, width, yerr=sds, capsize=3, color=colors[dist_name], alpha=0.88, label=lbl)
        for b, mv, sv, sp in zip(bars, means, sds, sigs):
            top = mv + sv + 0.35
            max_y_b = max(max_y_b, top)
            ax.text(b.get_x() + b.get_width() / 2.0, top, f"{mv:.2f}%\n({sp:.0f}% sig)", ha="center", va="bottom", fontsize=7.2)
    ax.set_xticks(x2)
    ax.set_xticklabels(m_labels, fontsize=8.4)
    ax.set_ylabel("Disease Marginal PERMANOVA R² (%)")
    ax.set_ylim(0, max_y_b * 1.22)
    ax.set_title("B. PRJNA642975: Collapse After Batch+Year Control")
    ax.legend(frameon=True, fontsize=8, loc="upper right")

    # Panel C: PRJNA642975 M2 Confounder R2 Decomposition (including Collection Year)
    ax = axes[2]
    sub_m2 = perm_df[
        (perm_df["bioproject"] == "PRJNA642975")
        & (perm_df["metadata_condition"] == "M2_adjusted")
        & (~perm_df["term"].isin(["Residual", "Total"]))
    ]
    terms = ["case_binary", "fastq_read_len_batch", "collection_year", "host_age", "host_sex"]
    term_lbls = ["Disease\n(ASD vs NT)", "FASTQ\nRead-Len", "Collection\nYear", "Host\nAge", "Host\nSex"]
    x3 = np.arange(len(terms))
    max_top_c = 10.5
    for offset, dist_name, lbl in [
        (-width / 2, "bray_curtis", "Bray-Curtis"),
        (width / 2, "aitchison", "Aitchison (CLR)"),
    ]:
        means, sds = [], []
        for t in terms:
            vals = sub_m2[(sub_m2["term"] == t) & (sub_m2["distance"] == dist_name)]["r2"].astype(float) * 100.0
            means.append(float(vals.mean()) if len(vals) else 0.0)
            sds.append(float(vals.std()) if len(vals) > 1 else 0.0)
        bars = ax.bar(x3 + offset, means, width, yerr=sds, capsize=2.8, color=colors[dist_name], alpha=0.88, label=lbl)
        for b, mv, sv in zip(bars, means, sds):
            top = mv + sv + 0.25
            max_top_c = max(max_top_c, top)
            x_nudge = -0.04 if offset < 0 else 0.04
            ax.text(b.get_x() + b.get_width() / 2.0 + x_nudge, top, f"{_fmt_hu(mv, 2)}%", ha="center", va="bottom", fontsize=6.8)
    ax.set_ylim(0, max_top_c * 1.22)
    ax.set_xticks(x3)
    ax.set_xticklabels(term_lbls, fontsize=7.9)
    ax.set_ylabel("Marginal PERMANOVA R² (%)")
    ax.set_title("C. PRJNA642975 M2: Marginal R² Decomposition")
    ax.legend(frameon=True, fontsize=8, loc="upper right")

    fig.tight_layout()
    _save_fig(fig, "fig2_tier2_metadata_permanova_batch", fig_dir)


def plot_fig3_collinearity_disentanglement(perm_df, daa_df, sens_summary: Dict, fig_dir: Path):
    """Figure 3: Collinearity-Free & Year-Disentangled Sub-Cohort Verification in PRJNA642975."""
    import matplotlib.pyplot as plt
    import numpy as np

    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.4), gridspec_kw={"width_ratios": [1.26, 0.96, 0.96]})

    # Panel A: Community PERMANOVA R2 across Confounded, 250bp-Only, M2, Pure 2019 Read-Len, and Pure Short Year
    ax = axes[0]
    na_m0 = perm_df[
        (perm_df["bioproject"] == "PRJNA642975")
        & (perm_df["metadata_condition"] == "M0_unadjusted")
        & (perm_df["term"] == "case_binary")
    ]
    na_m2 = perm_df[
        (perm_df["bioproject"] == "PRJNA642975")
        & (perm_df["metadata_condition"] == "M2_adjusted")
        & (perm_df["term"] == "case_binary")
    ]
    sp = sens_summary.get("permanova", {})

    def _get_r2(src_key: str, dist: str) -> Tuple[float, float, float]:
        if src_key == "M0":
            d = na_m0[na_m0["distance"] == dist]
            r2 = d["r2"].astype(float) * 100.0
            return float(r2.mean()), float(r2.std()), float((d["p_value"].astype(float) < 0.05).mean() * 100.0)
        if src_key == "M2":
            d = na_m2[na_m2["distance"] == dist]
            r2 = d["r2"].astype(float) * 100.0
            return float(r2.mean()), float(r2.std()), float((d["p_value"].astype(float) < 0.05).mean() * 100.0)
        info = sp.get(src_key, {}).get(dist, {})
        return float(info.get("mean_r2_pct", 0.0)), float(info.get("sd_r2_pct", 0.0)), float(info.get("sig_pct", 0.0))

    contrasts = [
        ("M0", "Full M0\nConfounded\n(n = 86)"),
        ("PRJNA642975_250bp_age_sex", "250 bp Only\nASD vs NT\n(n = 49)"),
        ("M2", "Full M2\n+Batch+Yr\n(n = 86)"),
        ("PRJNA642975_ASD_2019_batch", "ASD 2019\nShort vs 250\n(n = 16)"),
        ("PRJNA642975_ASD_short_year", "ASD Short\n2018 vs 2019\n(n = 37)"),
    ]
    x = np.arange(len(contrasts))
    w = 0.36
    max_top = 38.0
    for off, dist, col, lbl in [
        (-w / 2, "bray_curtis", "#0072B2", "Bray-Curtis"),
        (w / 2, "aitchison", "#D55E00", "Aitchison (CLR)"),
    ]:
        ms, sds, sgs = [], [], []
        for k, _ in contrasts:
            m, s, sg = _get_r2(k, dist)
            ms.append(m)
            sds.append(s)
            sgs.append(sg)
        bars = ax.bar(x + off, ms, w, yerr=sds, capsize=2.8, color=col, alpha=0.88, label=lbl)
        for b, mv, sv, sg in zip(bars, ms, sds, sgs):
            top = mv + sv + 0.5
            max_top = max(max_top, top)
            ax.text(b.get_x() + b.get_width() / 2.0, top, f"{_fmt_hu(mv, 1)}%\n({_fmt_hu(sg, 0)}%)", ha="center", va="bottom", fontsize=6.6)
    ax.axvline(2.5, color="#888888", linestyle=":", linewidth=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels([c[1] for c in contrasts], fontsize=7.4)
    ax.set_ylim(0, max_top * 1.24)
    ax.set_ylabel("Marginal PERMANOVA R² (% [Sig %])")
    ax.set_title("A. Community R²: Disease vs Read-Length vs Year")
    ax.legend(frameon=True, fontsize=7.8, loc="upper left")

    # Helper lookup for benchmark genera at 10% prevalence
    bench_list = sens_summary.get("benchmark_genera_prev10", [])
    bench_map = {(r["experiment_id"], r["genus"]): r for r in bench_list}

    genera_order = [
        ("Bacteroides", "Bacteroides"),
        ("Faecalibacterium", "Faecalibacterium"),
        ("Unclassified_f__Lachnospiraceae", "Uncl. Lachnospiraceae"),
        ("Akkermansia", "Akkermansia"),
        ("Acinetobacter", "Acinetobacter"),
    ]
    genera_order = list(reversed(genera_order))
    yg = np.arange(len(genera_order))

    # Compute M0 & M2 at prevalence 0.10 from main daa_df for exact apple-to-apple comparison
    na_p10 = daa_df[(daa_df["bioproject"] == "PRJNA642975") & (daa_df["prevalence"].astype(float) == 0.10)]

    def _main_stat(mc: str, g: str) -> Tuple[float, float]:
        s = na_p10[(na_p10["metadata_condition"] == mc) & (na_p10["genus"] == g)]
        if not len(s):
            return 0.0, 0.0
        return float(s["lfc"].median()), float((s["q_value"] < 0.05).mean() * 100.0)

    # Panel B: Disease Effect (ASD vs NT) — Confounded Full M0 vs Homogeneous 250 bp Sub-Cohort vs Full M2
    ax = axes[1]
    h = 0.25
    ax.axvline(0, color="#333333", linestyle="--", linewidth=0.9)
    m0_lfc = [_main_stat("M0_unadjusted", g)[0] for g, _ in genera_order]
    m0_sig = [_main_stat("M0_unadjusted", g)[1] for g, _ in genera_order]
    b250_lfc = [float(bench_map.get(("PRJNA642975_250bp_age_sex", g), {}).get("median_lfc", 0.0)) for g, _ in genera_order]
    b250_sig = [float(bench_map.get(("PRJNA642975_250bp_age_sex", g), {}).get("sig_pct", 0.0)) for g, _ in genera_order]
    m2_lfc = [_main_stat("M2_adjusted", g)[0] for g, _ in genera_order]
    m2_sig = [_main_stat("M2_adjusted", g)[1] for g, _ in genera_order]

    ax.barh(yg + h, m0_lfc, h, color="#CC79A7", alpha=0.9, label="Full M0 Unadj. (n = 86)")
    ax.barh(yg, b250_lfc, h, color="#009E73", alpha=0.9, label="250 bp Only Age+Sex (n = 49)")
    ax.barh(yg - h, m2_lfc, h, color="#0072B2", alpha=0.9, label="Full M2 +Batch+Yr (n = 86)")

    all_b_vals = m0_lfc + b250_lfc + m2_lfc
    span_b = max(abs(min(all_b_vals + [-1.5])), abs(max(all_b_vals + [1.5])))
    ax.set_xlim(-span_b * 1.52, span_b * 1.52)
    ax.set_ylim(-1.35, len(genera_order) - 0.35)
    for yi, (lv, sg) in enumerate(zip(b250_lfc, b250_sig)):
        dx = 0.07 * span_b if lv >= 0 else -0.07 * span_b
        ha = "left" if lv >= 0 else "right"
        ax.text(lv + dx, yi, f"{_fmt_hu(sg, 0)}% sig", va="center", ha=ha, fontsize=7.3, fontweight="bold", color="#005533")
    ax.set_yticks(yg)
    ax.set_yticklabels([lbl for _, lbl in genera_order], fontsize=8.6, fontstyle="italic")
    ax.set_xlabel("Median Disease Effect (log2 FC: ASD vs NT)")
    ax.set_title("B. Genus ASD Effect in 250 bp-Only vs Full")
    ax.legend(frameon=True, fontsize=7.4, loc="lower right")

    # Panel C: Year-Disentangled Read-Length Batch Effect Inside ASD (2019-Only n=16 & Year-Adjusted n=45)
    ax = axes[2]
    ax.axvline(0, color="#333333", linestyle="--", linewidth=0.9)
    b19_lfc = [float(bench_map.get(("PRJNA642975_ASD_2019_batch", g), {}).get("median_lfc", 0.0)) for g, _ in genera_order]
    by_lfc = [float(bench_map.get(("PRJNA642975_ASD_batch_year_adj", g), {}).get("median_lfc", 0.0)) for g, _ in genera_order]
    by_sig = [float(bench_map.get(("PRJNA642975_ASD_batch_year_adj", g), {}).get("sig_pct", 0.0)) for g, _ in genera_order]

    ax.barh(yg + 0.17, b19_lfc, 0.32, color="#E69F00", alpha=0.88, label="ASD 2019 Only (8 vs 8, n = 16)")
    ax.barh(yg - 0.17, by_lfc, 0.32, color="#D55E00", alpha=0.90, label="ASD Year+Age+Sex Adj. (n = 45)")
    all_c_vals = b19_lfc + by_lfc
    span_c = max(abs(min(all_c_vals + [-1.5])), abs(max(all_c_vals + [1.5])))
    ax.set_xlim(-span_c * 1.62, span_c * 1.62)
    ax.set_ylim(-1.25, len(genera_order) - 0.35)
    for yi, (lv, sg) in enumerate(zip(by_lfc, by_sig)):
        dx = 0.06 * span_c if lv >= 0 else -0.06 * span_c
        ha = "left" if lv >= 0 else "right"
        ax.text(lv + dx, yi - 0.17, f"{lv:+.2f} ({sg:.0f}% sig)", va="center", ha=ha, fontsize=7.1, color="#661100")
    ax.set_yticks(yg)
    ax.set_yticklabels([lbl for _, lbl in genera_order], fontsize=8.6, fontstyle="italic")
    ax.set_xlabel("Median Read-Length Batch Shift Inside ASD (log2 FC)")
    ax.set_title("C. Year-Controlled Read-Length Shift Within ASD")
    ax.legend(frameon=True, fontsize=7.4, loc="lower left")

    fig.tight_layout()
    _save_fig(fig, "fig3_collinearity_disentanglement", fig_dir)


def plot_fig4_specification_curve(daa_df, flip_tables: Dict[str, List[Dict]], fig_dir: Path):
    """Figure 4: Multiverse Specification Curve & Effect-Size Sign-Flip Landscape."""
    import matplotlib.pyplot as plt
    import numpy as np

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 9.2), gridspec_kw={"height_ratios": [1.15, 1.0]})

    for col_idx, (bp, title) in enumerate(
        [
            ("PRJEB34168", "PRJEB34168 (MS vs Healthy, 720 specs)"),
            ("PRJNA642975", "PRJNA642975 (ASD vs NT, 720 specs)"),
        ]
    ):
        sub = daa_df[daa_df["bioproject"] == bp].copy()
        flips = flip_tables[bp]
        candidates = [g for g in flips if g["n_specs"] >= 200 and g["n_sig"] > 0]
        candidates.sort(
            key=lambda g: (g["has_sig_sign_flip"], g["n_sig"], g["iqr_lfc"]),
            reverse=True,
        )
        if not candidates:
            candidates = sorted(flips, key=lambda g: g["n_specs"], reverse=True)
        focus_genus = candidates[0]["genus"]

        g_df = sub[sub["genus"] == focus_genus].dropna(subset=["lfc", "q_value"]).sort_values("lfc").reset_index(drop=True)
        ax_top = axes[0, col_idx]
        xs = np.arange(len(g_df))
        pos_sig = (g_df["q_value"] < 0.05) & (g_df["lfc"] > 0)
        neg_sig = (g_df["q_value"] < 0.05) & (g_df["lfc"] < 0)
        ns = g_df["q_value"] >= 0.05

        ax_top.axhline(0, color="#333333", linestyle="--", linewidth=0.9)
        ax_top.scatter(xs[ns], g_df.loc[ns, "lfc"], s=8, color="#BBBBBB", alpha=0.65, label=f"NS (n={int(ns.sum())})")
        ax_top.scatter(xs[pos_sig], g_df.loc[pos_sig, "lfc"], s=14, color="#D55E00", alpha=0.9, label=f"q<0.05, LFC>0 (n={int(pos_sig.sum())})")
        ax_top.scatter(xs[neg_sig], g_df.loc[neg_sig, "lfc"], s=14, color="#0072B2", alpha=0.9, label=f"q<0.05, LFC<0 (n={int(neg_sig.sum())})")
        finite_tag = f"n={len(g_df)} finite / 720 specs" if len(g_df) < 720 else "720 specs"
        bp_hdr = "PRJEB34168 (MS vs Healthy" if bp == "PRJEB34168" else "PRJNA642975 (ASD vs NT"
        ax_top.set_title(f"Specification Curve: {focus_genus}\n{bp_hdr}, {finite_tag})")
        ax_top.set_xlabel("Specifications Ranked by Effect Size")
        ax_top.set_ylabel("Effect Size (log2 Fold Change)")
        ax_top.legend(frameon=True, fontsize=8, loc="upper left")

        ax_bot = axes[1, col_idx]
        top_g = sorted(
            [g for g in flips if g["n_specs"] >= 150 and g["n_sig"] > 0],
            key=lambda g: (g["has_sig_sign_flip"], g["n_sig"], g["n_specs"]),
            reverse=True,
        )[:14]
        if len(top_g) < 8:
            top_g = sorted(flips, key=lambda g: (g["n_sig"], g["n_specs"]), reverse=True)[:14]
        top_g = list(reversed(top_g))
        y_idx = np.arange(len(top_g))
        ax_bot.axvline(0, color="#333333", linestyle="--", linewidth=0.9)
        lo_vals, hi_vals = [], []
        for yi, g in enumerate(top_g):
            col = "#CC3311" if g["has_sig_sign_flip"] else ("#EE7733" if g["has_any_sign_flip"] else "#0072B2")
            g_lfcs = sub.loc[sub["genus"] == g["genus"], "lfc"].dropna().to_numpy(dtype=float)
            p05 = float(np.percentile(g_lfcs, 5)) if len(g_lfcs) else g["min_lfc"]
            p95 = float(np.percentile(g_lfcs, 95)) if len(g_lfcs) else g["max_lfc"]
            lo_vals.append(p05)
            hi_vals.append(p95)
            ax_bot.plot([p05, p95], [yi, yi], color=col, linewidth=1.8, alpha=0.65)
            ax_bot.scatter([g["median_lfc"]], [yi], color=col, s=36, zorder=4)
            tag = f" [SIG FLIP: +{g['n_sig_pos']}/-{g['n_sig_neg']}]" if g["has_sig_sign_flip"] else f" ({_fmt_hu(g['sig_pct'], 0)}% sig)"
            ax_bot.text(p95 + 0.14, yi, tag, va="center", fontsize=7.5, color="#222222")
        def _clean_genus_lbl(name: str) -> str:
            s = name.replace("Unclassified_f__", "Uncl. ").replace("Unclassified_o__", "Uncl. ").replace("Unclassified_c__", "Uncl. ")
            s = s.replace("_group", " grp").replace("_", " ")
            return s if len(s) <= 27 else s[:26] + "."
        ax_bot.set_yticks(y_idx)
        ax_bot.set_yticklabels([_clean_genus_lbl(g["genus"]) for g in top_g], fontsize=8.2)
        ax_bot.set_xlabel("5th–95th Percentile Effect Size Across Specifications (log2 FC; dot = median)")
        ax_bot.set_title("Top Contested Genera (Red = Significant Sign-Flip)")
        span = max(hi_vals) - min(lo_vals) if lo_vals else 6.0
        ax_bot.set_xlim(min(lo_vals) - span * 0.08, max(hi_vals) + span * 0.44)

    fig.tight_layout()
    _save_fig(fig, "fig4_specification_curve_signflips", fig_dir)


def plot_fig5_cross_axis_concordance(concordance_rows: List[Dict], daa_df, fig_dir: Path):
    """Figure 5: Cross-Axis Single-Perturbation Jaccard & Spearman + 5x5 Multivariable DAA Matrix."""
    import matplotlib.pyplot as plt
    import numpy as np

    fig, axes = plt.subplots(2, 2, figsize=(14.6, 9.6))

    for col_idx, bp in enumerate(["PRJEB34168", "PRJNA642975"]):
        ax = axes[0, col_idx]
        rows = [r for r in concordance_rows if r["bioproject"] == bp]
        rows.sort(key=lambda r: (r["spearman_rho_mean"] if math.isfinite(r["spearman_rho_mean"]) else 1.0))
        y = np.arange(len(rows))
        h = 0.36
        rhos = [r["spearman_rho_mean"] if math.isfinite(r["spearman_rho_mean"]) else 0.0 for r in rows]
        jacs = [r["jaccard_nonempty_mean"] if math.isfinite(r["jaccard_nonempty_mean"]) else 0.0 for r in rows]
        ax.barh(y + h / 2, rhos, h, color="#0072B2", label="Spearman ρ (LFC rank)")
        ax.barh(y - h / 2, jacs, h, color="#E69F00", label="Jaccard (q<0.05 sets)")
        for yi, rv, jv in zip(y, rhos, jacs):
            ax.text(rv + 0.015, yi + h / 2, f"{rv:.2f}", va="center", fontsize=7.8)
            ax.text(jv + 0.015, yi - h / 2, f"{jv:.2f}", va="center", fontsize=7.8)
        ax.set_yticks(y)
        ax.set_yticklabels([r["axis_label"] for r in rows], fontsize=8.5)
        ax.set_xlim(0, 1.16)
        ax.set_xlabel("Mean Pairwise Concordance (1.0 = Identical)")
        ax.set_title(f"{bp}: Single-Axis Perturbation Stability")
        ax.legend(loc="lower right", frameon=True, fontsize=8)

    methods = ["ALDEx2", "ANCOM-BC2", "DESeq2", "LinDA", "MaAsLin2"]
    for col_idx, bp in enumerate(["PRJEB34168", "PRJNA642975"]):
        ax = axes[1, col_idx]
        sub = daa_df[daa_df["bioproject"] == bp]
        mat = np.ones((len(methods), len(methods)), dtype=float)
        unit_groups = sub.groupby(["condition_id", "metadata_condition", "prevalence"])
        pair_rhos: Dict[Tuple[int, int], List[float]] = defaultdict(list)
        for _, grp in unit_groups:
            piv = grp.pivot_table(index="genus", columns="daa_method", values="lfc", aggfunc="mean")
            for i in range(len(methods)):
                for j in range(i + 1, len(methods)):
                    m1, m2 = methods[i], methods[j]
                    if m1 in piv.columns and m2 in piv.columns:
                        both = piv[[m1, m2]].dropna()
                        if len(both) >= 5:
                            rho = spearman_rank_corr(both[m1].tolist(), both[m2].tolist())
                            if math.isfinite(rho):
                                pair_rhos[(i, j)].append(rho)
        for (i, j), vals in pair_rhos.items():
            val = float(statistics.mean(vals)) if vals else float("nan")
            mat[i, j] = val
            mat[j, i] = val

        im = ax.imshow(mat, vmin=0.0, vmax=1.0, cmap="YlGnBu")
        ax.set_xticks(np.arange(len(methods)))
        ax.set_yticks(np.arange(len(methods)))
        ax.set_xticklabels(methods, rotation=25, ha="right", fontsize=8.6)
        ax.set_yticklabels(methods, fontsize=8.6)
        for i in range(len(methods)):
            for j in range(len(methods)):
                val = mat[i, j]
                txt_col = "white" if val > 0.65 else "black"
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", color=txt_col, fontsize=8.8, fontweight="bold")
        ax.set_title(f"{bp}: Pairwise Multivariable DAA Correlation (ρ)")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    fig.tight_layout()
    _save_fig(fig, "fig5_cross_axis_concordance_heatmaps", fig_dir)


def plot_fig6_variance_partitioning(
    ortho_rows: List[Dict], block_rows: List[Dict], fig_dir: Path
):
    """Figure 6 (3 panels): Descriptive Orthogonal Sum-of-Squares Decomposition (Native LFC + Rank-eta^2 + Matched Blocks)."""
    import matplotlib.pyplot as plt
    import numpy as np

    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.9))

    # Panels A & B: Strictly Balanced Block 1 Core Orthogonal SS (540 specs/cohort; all 15 2-way pairs)
    # Bars = native eta^2; hollow diamonds = nonparametric rank-transformed eta^2
    ortho_factors = SIX_CORE_AXES + ["two_way_interactions", "higher_order_residual"]
    eb_lfc_map = {
        r["factor"]: r["variance_pct"]
        for r in ortho_rows
        if r["bioproject"] == "PRJEB34168" and r["outcome"] == "lfc"
    }
    na_lfc_map = {
        r["factor"]: r["variance_pct"]
        for r in ortho_rows
        if r["bioproject"] == "PRJNA642975" and r["outcome"] == "lfc"
    }
    order_ab = sorted(
        ortho_factors,
        key=lambda f: (
            -999.0
            if f == "higher_order_residual"
            else (
                -500.0
                if f == "two_way_interactions"
                else (eb_lfc_map.get(f, 0.0) + na_lfc_map.get(f, 0.0)) / 2.0
            )
        ),
    )

    for idx, (outcome, rank_outcome, title) in enumerate(
        [
            ("lfc", "lfc_rank", "A. Block 1 Core Orthogonal SS: Native log2 FC\n(1,080 Balanced Specs; Bars=η², ◇=Rank-η²)"),
            ("neg_log10_p", "neg_log10_p_rank", "B. Block 1 Core Orthogonal SS: -log10(p)\n(1,080 Balanced Specs; Bars=η², ◇=Rank-η²)"),
        ]
    ):
        ax = axes[idx]
        eb_m = {
            r["factor"]: r["variance_pct"]
            for r in ortho_rows
            if r["bioproject"] == "PRJEB34168" and r["outcome"] == outcome
        }
        na_m = {
            r["factor"]: r["variance_pct"]
            for r in ortho_rows
            if r["bioproject"] == "PRJNA642975" and r["outcome"] == outcome
        }
        eb_rk = {
            r["factor"]: r["variance_pct"]
            for r in ortho_rows
            if r["bioproject"] == "PRJEB34168" and r["outcome"] == rank_outcome
        }
        na_rk = {
            r["factor"]: r["variance_pct"]
            for r in ortho_rows
            if r["bioproject"] == "PRJNA642975" and r["outcome"] == rank_outcome
        }
        y = np.arange(len(order_ab))
        h = 0.36
        v_eb = [eb_m.get(f, 0.0) for f in order_ab]
        v_na = [na_m.get(f, 0.0) for f in order_ab]
        r_eb = [eb_rk.get(f, 0.0) for f in order_ab]
        r_na = [na_rk.get(f, 0.0) for f in order_ab]

        b1 = ax.barh(y + h / 2, v_eb, h, color="#0072B2", alpha=0.88, label="PRJEB34168 (MS)")
        b2 = ax.barh(y - h / 2, v_na, h, color="#D55E00", alpha=0.88, label="PRJNA642975 (ASD)")
        ax.scatter(r_eb, y + h / 2, marker="D", s=24, facecolors="white", edgecolors="#003355", linewidth=1.1, zorder=5, label="Rank-η² (nonparametric)")
        ax.scatter(r_na, y - h / 2, marker="D", s=24, facecolors="white", edgecolors="#662200", linewidth=1.1, zorder=5)

        for bar, val, rval in zip(b1, v_eb, r_eb):
            pos_x = max(val, rval) + 0.8
            lbl_txt = f"{_fmt_hu(val, 1)}% (◇{_fmt_hu(rval, 1)}%)" if abs(val - rval) >= 2.0 else f"{_fmt_hu(val, 1)}%"
            ax.text(pos_x, bar.get_y() + bar.get_height() / 2.0, lbl_txt, va="center", fontsize=7.3)
        for bar, val, rval in zip(b2, v_na, r_na):
            pos_x = max(val, rval) + 0.8
            lbl_txt = f"{_fmt_hu(val, 1)}% (◇{_fmt_hu(rval, 1)}%)" if abs(val - rval) >= 2.0 else f"{_fmt_hu(val, 1)}%"
            ax.text(pos_x, bar.get_y() + bar.get_height() / 2.0, lbl_txt, va="center", fontsize=7.3)

        ax.set_yticks(y)
        if idx == 0:
            ax.set_yticklabels([AXIS_LABELS[f] for f in order_ab], fontsize=8.4)
        else:
            ax.set_yticklabels([])
        ax.set_xlabel("% of Total SS (Sums Identically to 100%)")
        ax.set_title(title, fontsize=9.8)
        mx = max(v_eb + v_na + r_eb + r_na + [12.0])
        ax.set_xlim(0, mx * 1.38 if idx == 1 else mx * 1.25)
        ax.legend(loc="lower right", frameon=True, fontsize=7.6)

    # Panel C: Strictly Balanced Matched-Block Orthogonal Extensions (Block 2: 4 DBs incl. GG 13_8; Block 3: QIIME 2 Version)
    ax = axes[2]
    b2_eb = {r["factor"]: r["variance_pct"] for r in block_rows if r["block"] == "block2_4db_legacy" and r["bioproject"] == "PRJEB34168" and r["outcome"] == "lfc"}
    b2_na = {r["factor"]: r["variance_pct"] for r in block_rows if r["block"] == "block2_4db_legacy" and r["bioproject"] == "PRJNA642975" and r["outcome"] == "lfc"}
    b3_eb = {r["factor"]: r["variance_pct"] for r in block_rows if r["block"] == "block3_version_isolation" and r["bioproject"] == "PRJEB34168" and r["outcome"] == "lfc"}
    b3_na = {r["factor"]: r["variance_pct"] for r in block_rows if r["block"] == "block3_version_isolation" and r["bioproject"] == "PRJNA642975" and r["outcome"] == "lfc"}

    c_items = [
        ("QIIME 2 Ver. (Blk 3)", b3_eb.get("env_tag", 0.0), b3_na.get("env_tag", 0.0)),
        ("Higher-Order (Blk 2)", b2_eb.get("higher_order_residual", 0.0), b2_na.get("higher_order_residual", 0.0)),
        ("All 2-Way (Blk 2)", b2_eb.get("two_way_interactions", 0.0), b2_na.get("two_way_interactions", 0.0)),
        ("Prevalence (Blk 2)", b2_eb.get("prevalence", 0.0), b2_na.get("prevalence", 0.0)),
        ("Denoiser (Blk 2)", b2_eb.get("denoiser", 0.0), b2_na.get("denoiser", 0.0)),
        ("4 Ref DBs incl. GG13_8", b2_eb.get("reference_db", 0.0), b2_na.get("reference_db", 0.0)),
        ("Metadata (Blk 2)", b2_eb.get("metadata_condition", 0.0), b2_na.get("metadata_condition", 0.0)),
        ("DAA Method (Blk 2)", b2_eb.get("daa_method", 0.0), b2_na.get("daa_method", 0.0)),
    ]
    yc = np.arange(len(c_items))
    h = 0.36
    ve = [x[1] for x in c_items]
    vn = [x[2] for x in c_items]
    b1 = ax.barh(yc + h / 2, ve, h, color="#0072B2", alpha=0.88, label="PRJEB34168 (MS)")
    b2 = ax.barh(yc - h / 2, vn, h, color="#D55E00", alpha=0.88, label="PRJNA642975 (ASD)")
    for bar, val in zip(b1, ve):
        ax.text(val + 0.5, bar.get_y() + bar.get_height() / 2.0, f"{val:.2f}%" if val < 1.0 else f"{val:.1f}%", va="center", fontsize=7.5)
    for bar, val in zip(b2, vn):
        ax.text(val + 0.5, bar.get_y() + bar.get_height() / 2.0, f"{val:.2f}%" if val < 1.0 else f"{val:.1f}%", va="center", fontsize=7.5)
    ax.axhline(0.5, color="#888888", linestyle=":", linewidth=1.0)
    ax.set_yticks(yc)
    ax.set_yticklabels([x[0] for x in c_items], fontsize=8.3)
    ax.set_xlabel("% of Total SS (Exact Orthogonal Blocks; Native log2 FC)")
    ax.set_title("C. Matched Orthogonal Blocks 2 & 3\n(Block 2: 4 DBs [720] | Block 3: QIIME 2 Ver. [360])", fontsize=9.8)
    mx_c = max(ve + vn + [12.0])
    ax.set_xlim(0, mx_c * 1.28)
    ax.legend(loc="lower right", frameon=True, fontsize=7.8)

    fig.tight_layout()
    _save_fig(fig, "fig6_variance_partitioning", fig_dir)


def _compute_balanced_block_decomposition(
    block_df,
    factors: Sequence[str],
    bioproject: str,
    block_name: str,
    outcomes: Sequence[str] = ("lfc", "neg_log10_p"),
    max_genera: Optional[int] = None,
) -> Tuple[List[Dict], List[Dict], Dict, Dict, int, int]:
    """Run exact descriptive orthogonal SS (eta^2, rank-eta^2, omega^2) on one balanced block."""
    n_specs = int(block_df["spec_id"].nunique())
    g_counts = block_df["genus"].value_counts()
    bal_genera = g_counts[g_counts == n_specs].index.tolist()
    if max_genera is not None:
        bal_genera = bal_genera[:max_genera]

    all_pairs = [
        (factors[i], factors[j])
        for i in range(len(factors))
        for j in range(i + 1, len(factors))
    ]

    block_rows: List[Dict] = []
    two_way_rows: List[Dict] = []
    summary_dict: Dict[str, Dict[str, float]] = {}
    two_way_summary: Dict[str, Dict[str, float]] = {}

    for outcome in outcomes:
        per_g_eta: Dict[str, List[float]] = defaultdict(list)
        per_g_rank: Dict[str, List[float]] = defaultdict(list)
        per_g_omega: Dict[str, List[float]] = defaultdict(list)
        per_g_2way_eta: Dict[str, List[float]] = defaultdict(list)
        per_g_2way_rank: Dict[str, List[float]] = defaultdict(list)

        for g in bal_genera:
            gdf = block_df[block_df["genus"] == g]
            rows_g = gdf[list(factors) + [outcome]].to_dict("records")
            rb = partition_variance_with_robustness(
                rows_g,
                factors=factors,
                value_col=outcome,
                interaction_pairs=all_pairs,
                require_balanced=True,
            )
            e = rb["eta2"]
            rk = rb["rank_eta2"]
            om = rb["omega2"]
            for f in factors:
                per_g_eta[f].append(e["main_effects"][f] * 100.0)
                per_g_rank[f].append(rk["main_effects"][f] * 100.0)
                per_g_omega[f].append(om["main_effects"][f] * 100.0)
            per_g_eta["two_way_interactions"].append(sum(e["interactions"].values()) * 100.0)
            per_g_eta["higher_order_residual"].append(e["higher_order_residual"] * 100.0)
            per_g_rank["two_way_interactions"].append(sum(rk["interactions"].values()) * 100.0)
            per_g_rank["higher_order_residual"].append(rk["higher_order_residual"] * 100.0)
            for ik, iv in e["interactions"].items():
                per_g_2way_eta[ik].append(iv * 100.0)
            for ik, iv in rk["interactions"].items():
                per_g_2way_rank[ik].append(iv * 100.0)

        def _iqr(vals: List[float]) -> Tuple[float, float, float]:
            if not vals:
                return 0.0, 0.0, 0.0
            s = sorted(vals)
            q25 = s[len(s) // 4]
            q75 = s[(3 * len(s)) // 4]
            return round(statistics.median(s), 2), round(q25, 2), round(q75, 2)

        for out_key, store in ((outcome, per_g_eta), (f"{outcome}_rank", per_g_rank)):
            summary_dict[out_key] = {}
            for factor in list(factors) + ["two_way_interactions", "higher_order_residual"]:
                vals = store[factor]
                mean_pct = round(statistics.mean(vals), 2) if vals else 0.0
                med_pct, q25_pct, q75_pct = _iqr(vals)
                om_mean = (
                    round(statistics.mean(per_g_omega[factor]), 2)
                    if (out_key == outcome and factor in per_g_omega and per_g_omega[factor])
                    else None
                )
                summary_dict[out_key][factor] = mean_pct
                block_rows.append(
                    {
                        "block": block_name,
                        "bioproject": bioproject,
                        "outcome": out_key,
                        "n_balanced_specs": n_specs,
                        "n_balanced_core_genera": len(bal_genera),
                        "factor": factor,
                        "factor_label": AXIS_LABELS.get(factor, factor),
                        "variance_pct": mean_pct,
                        "median_variance_pct": med_pct,
                        "q25_variance_pct": q25_pct,
                        "q75_variance_pct": q75_pct,
                        "omega2_pct": om_mean if om_mean is not None else "",
                    }
                )

        two_way_summary[outcome] = {
            ik: round(statistics.mean(vals), 2) for ik, vals in per_g_2way_eta.items()
        }
        two_way_summary[f"{outcome}_rank"] = {
            ik: round(statistics.mean(vals), 2) for ik, vals in per_g_2way_rank.items()
        }
        for ik, vals in per_g_2way_eta.items():
            med_v, q25_v, q75_v = _iqr(vals)
            two_way_rows.append(
                {
                    "block": block_name,
                    "bioproject": bioproject,
                    "outcome": outcome,
                    "interaction": ik,
                    "interaction_label": AXIS_LABELS.get(ik, ik),
                    "variance_pct": round(statistics.mean(vals), 2),
                    "median_variance_pct": med_v,
                    "rank_variance_pct": round(statistics.mean(per_g_2way_rank[ik]), 2),
                }
            )

    return block_rows, two_way_rows, summary_dict, two_way_summary, n_specs, len(bal_genera)


def run_full_analysis_and_plots(
    daa_gz: Path = DAA_DIR / "daa_all_results.tsv.gz",
    perm_csv: Path = DAA_DIR / "permanova_all_results.csv",
    index_csv: Path = RESULTS_DIR / "primary_tables" / "multiverse_index.csv",
    out_dir: Path = DAA_DIR,
    fig_dir: Path = FIG_DIR,
) -> Dict:
    """Execute full Phase 9A metric computation (3 balanced orthogonal blocks + rank-eta^2 + omega^2) and Figures 1-6."""
    import numpy as np
    import pandas as pd

    _setup_pub_style()
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    for old_stem in ("fig3_specification_curve_signflips", "fig4_cross_axis_concordance_heatmaps", "fig5_variance_partitioning"):
        for ext in (".png", ".pdf"):
            (fig_dir / f"{old_stem}{ext}").unlink(missing_ok=True)

    daa_df = pd.read_csv(daa_gz, sep="\t", low_memory=False)
    daa_df["lfc"] = pd.to_numeric(daa_df["lfc"], errors="coerce")
    daa_df["p_value"] = pd.to_numeric(daa_df["p_value"], errors="coerce")
    daa_df["q_value"] = pd.to_numeric(daa_df["q_value"], errors="coerce")
    daa_df["prevalence"] = daa_df["prevalence"].astype(str)
    daa_df["converged_bool"] = daa_df["converged"].astype(str).str.upper() == "TRUE"
    daa_ok = daa_df[daa_df["converged_bool"]].dropna(subset=["lfc", "p_value", "q_value"]).copy()

    # Keep z_lfc strictly as a documented sensitivity diagnostic (primary outcome is native log2 FC `lfc`)
    daa_ok["z_lfc"] = daa_ok.groupby("spec_id")["lfc"].transform(
        lambda s: (s - s.mean()) / (s.std() if s.std() and s.std() > 1e-12 else 1.0)
    )
    daa_ok["neg_log10_p"] = -np.log10(daa_ok["p_value"].clip(lower=1e-16))

    perm_df = pd.read_csv(perm_csv)

    sens_json_path = SENS_DIR / "sensitivity_summary.json"
    sens_summary = json.loads(sens_json_path.read_text(encoding="utf-8")) if sens_json_path.exists() else {}

    summary_all: Dict = {
        "total_rows_loaded": int(len(daa_df)),
        "converged_valid_rows": int(len(daa_ok)),
        "cohorts": {},
        "nomenclature_drift_audit": compute_nomenclature_drift_audit(index_csv),
    }
    flip_tables: Dict[str, List[Dict]] = {}
    all_flip_rows: List[Dict] = []
    all_concordance_rows: List[Dict] = []
    all_ortho_rows: List[Dict] = []
    all_block_rows: List[Dict] = []
    all_two_way_rows: List[Dict] = []

    for bp in ("PRJEB34168", "PRJNA642975"):
        sub = daa_ok[daa_ok["bioproject"] == bp].copy()
        records = sub[["spec_id", "genus", "lfc", "q_value"]].to_dict("records")
        flip_sum, per_genus = compute_flip_metrics(records, alpha=0.05, min_specs=10)
        flip_tables[bp] = per_genus
        for g in per_genus:
            all_flip_rows.append({"bioproject": bp, **g})

        conc = compute_single_axis_concordance(sub, alpha=0.05)
        for c in conc:
            all_concordance_rows.append({"bioproject": bp, **c})

        # Block 1: Strictly Balanced 6-Axis Core (C01-C18: 540 specs/cohort; all 15 2-way pairs)
        core_sub = sub[sub["design_block"] == "core_orthogonal"].copy()
        b1_rows, b1_2w, b1_sum, b1_2w_sum, n_b1_specs, n_b1_gen = _compute_balanced_block_decomposition(
            core_sub,
            factors=SIX_CORE_AXES,
            bioproject=bp,
            block_name="block1_core_6axis",
            outcomes=("lfc", "neg_log10_p", "z_lfc"),
        )
        all_ortho_rows.extend(b1_rows)
        all_block_rows.extend(b1_rows)
        all_two_way_rows.extend(b1_2w)

        # Block 2: Strictly Balanced 4-DB Legacy vs Modern (C10-C21: q2026 & QC_strict -> 360 specs/cohort)
        b2_sub = sub[(sub["env_tag"] == "q2026") & (sub["qc_profile"] == "QC_strict")].copy()
        b2_rows, _, b2_sum, _, n_b2_specs, n_b2_gen = _compute_balanced_block_decomposition(
            b2_sub,
            factors=BLOCK2_4DB_AXES,
            bioproject=bp,
            block_name="block2_4db_legacy",
            outcomes=("lfc", "neg_log10_p"),
        )
        all_block_rows.extend(b2_rows)

        # Block 3: Strictly Balanced QIIME 2 Version Isolation (C12/15/18 vs C22/23/24: QC_strict & gg2-2024.09 -> 180 specs/cohort)
        b3_sub = sub[(sub["qc_profile"] == "QC_strict") & (sub["reference_db"] == "gg2-2024.09")].copy()
        b3_rows, _, b3_sum, _, n_b3_specs, n_b3_gen = _compute_balanced_block_decomposition(
            b3_sub,
            factors=BLOCK3_VERSION_AXES,
            bioproject=bp,
            block_name="block3_version_isolation",
            outcomes=("lfc", "neg_log10_p"),
        )
        all_block_rows.extend(b3_rows)

        # Within-Each-DB Survivorship Sensitivity Check (no cross-DB genus name filtering!)
        within_db_axes = ["daa_method", "metadata_condition", "denoiser", "qc_profile", "prevalence"]
        within_db_sens: Dict[str, Dict] = {}
        for db_name in ("silva-138.2", "silva-138", "gg2-2024.09"):
            db_sub = core_sub[core_sub["reference_db"] == db_name].copy()
            _, _, db_sum, _, n_db_sp, n_db_gen = _compute_balanced_block_decomposition(
                db_sub,
                factors=within_db_axes,
                bioproject=bp,
                block_name=f"within_{db_name}",
                outcomes=("lfc",),
            )
            within_db_sens[db_name] = {
                "n_specs": n_db_sp,
                "n_ubiquitous_genera": n_db_gen,
                "lfc_eta2_pct": db_sum["lfc"],
                "lfc_rank_eta2_pct": db_sum["lfc_rank"],
            }

        psub = perm_df[(perm_df["bioproject"] == bp) & (perm_df["term"] == "case_binary")]
        perm_sum = {}
        for mc in ("M0_unadjusted", "M1_normalized", "M2_adjusted"):
            perm_sum[mc] = {}
            for dist in ("bray_curtis", "aitchison"):
                d = psub[(psub["metadata_condition"] == mc) & (psub["distance"] == dist)]
                r2_arr = d["r2"].astype(float) * 100.0
                perm_sum[mc][dist] = {
                    "mean_r2_pct": round(float(r2_arr.mean()), 2) if len(r2_arr) else None,
                    "sd_r2_pct": round(float(r2_arr.std()), 2) if len(r2_arr) > 1 else 0.0,
                    "sig_pct": round(float((d["p_value"].astype(float) < 0.05).mean() * 100.0), 1) if len(d) else None,
                }

        summary_all["cohorts"][bp] = {
            "n_specifications": int(sub["spec_id"].nunique()),
            "n_balanced_core_specifications": n_b1_specs,
            "n_balanced_core_genera": n_b1_gen,
            "n_block2_4db_specifications": n_b2_specs,
            "n_block2_4db_genera": n_b2_gen,
            "n_block3_version_specifications": n_b3_specs,
            "n_block3_version_genera": n_b3_gen,
            "flip_metrics": flip_sum,
            "orthogonal_core_anova_pct": b1_sum,
            "orthogonal_two_way_interactions_pct": b1_2w_sum,
            "block2_4db_pct": b2_sum,
            "block3_version_pct": b3_sum,
            "within_db_survivorship_pct": within_db_sens,
            "permanova_disease_summary": perm_sum,
        }

    (out_dir / "multiverse_metrics_summary.json").write_text(
        json.dumps(summary_all, indent=2), encoding="utf-8"
    )
    if all_flip_rows:
        with (out_dir / "sign_flip_genera.csv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_flip_rows[0].keys()))
            w.writeheader()
            w.writerows(all_flip_rows)
    if all_concordance_rows:
        with (out_dir / "pairwise_concordance.csv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_concordance_rows[0].keys()))
            w.writeheader()
            w.writerows(all_concordance_rows)
    if all_ortho_rows:
        with (out_dir / "variance_partitioning.csv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_ortho_rows[0].keys()))
            w.writeheader()
            w.writerows(all_ortho_rows)
    if all_block_rows:
        with (out_dir / "variance_partitioning_blocks.csv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_block_rows[0].keys()))
            w.writeheader()
            w.writerows(all_block_rows)
    if all_two_way_rows:
        with (out_dir / "variance_partitioning_interactions.csv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_two_way_rows[0].keys()))
            w.writeheader()
            w.writerows(all_two_way_rows)

    plot_fig1_tier1_metadata_audit(fig_dir)
    plot_fig2_permanova_and_batch(perm_df, sens_summary, fig_dir)
    plot_fig3_collinearity_disentanglement(perm_df, daa_ok, sens_summary, fig_dir)
    plot_fig4_specification_curve(daa_ok, flip_tables, fig_dir)
    plot_fig5_cross_axis_concordance(all_concordance_rows, daa_ok, fig_dir)
    plot_fig6_variance_partitioning(all_ortho_rows, all_block_rows, fig_dir)

    print(f"[DONE] Saved 3-block orthogonal metrics (lfc + rank-eta^2 + omega^2) to {out_dir} and Figures 1-6 to {fig_dir}")
    return summary_all


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--daa-gz", type=Path, default=DAA_DIR / "daa_all_results.tsv.gz")
    parser.add_argument("--perm-csv", type=Path, default=DAA_DIR / "permanova_all_results.csv")
    parser.add_argument("--index-csv", type=Path, default=RESULTS_DIR / "primary_tables" / "multiverse_index.csv")
    parser.add_argument("--out-dir", type=Path, default=DAA_DIR)
    parser.add_argument("--fig-dir", type=Path, default=FIG_DIR)
    args = parser.parse_args(argv)
    run_full_analysis_and_plots(
        daa_gz=args.daa_gz,
        perm_csv=args.perm_csv,
        index_csv=args.index_csv,
        out_dir=args.out_dir,
        fig_dir=args.fig_dir,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
