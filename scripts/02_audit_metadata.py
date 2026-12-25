#!/usr/bin/env python3
"""Audit Tier 1 public 16S metadata and generate Tier 2 M0/M1/M2 metadata tables.

Implements Experiment 2 metrics from plan.md:
1. MIxS-MIMS 12-field valid vs. pseudo-missing compliance rates
2. Lexical/format Shannon entropy across key biological and spatiotemporal attributes
3. Geographic (lat/lon vs. country bounding box) & temporal (collection_date vs. first_public)
   logical consistency audits
4. Tier 2 M0 (Raw) / M1 (Rule-Normalized) / M2 (Confounder-Adjusted) metadata tables and
   QIIME 2 PairedEndFastqManifestPhred33v2 helpers for PRJEB34168 and PRJNA642975.
"""

import argparse
import csv
import json
import math
import os
import re
import statistics
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

WORKSPACE_DIR = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
TIER1_JSONL = WORKSPACE_DIR / "data" / "tier1_metadata" / "tier1_samples.jsonl"
TIER2_META_DIR = WORKSPACE_DIR / "data" / "tier2_metadata"
RESULTS_DIR = WORKSPACE_DIR / "results"
USER_AGENT = "MicrobiomeUncertaintyStudy/1.0 (mailto:research@example.org)"

PSEUDO_MISSING_TOKENS = {
    "",
    "na",
    "n/a",
    "nan",
    "none",
    "null",
    "missing",
    "unknown",
    "not collected",
    "not applicable",
    "not provided",
    "not available",
    "not determined",
    "not reported",
    "restricted access",
    "unclassified",
    "unspecified",
    "-",
    "--",
    "nd",
    "n.a.",
    "n.d.",
    "not_applicable",
    "not_collected",
    "not_provided",
    "missing: not collected",
    "missing: not provided",
    "missing: restricted access",
    "missing: data agreement established pre-2023",
    "missing: control sample",
    "missing: sample group",
    "missing: third party data",
}

# Generous bounding boxes (lat_min, lat_max, lon_min, lon_max) for major countries
COUNTRY_BBOXES = {
    "usa": (18.0, 72.0, -180.0, -65.0),
    "united states": (18.0, 72.0, -180.0, -65.0),
    "china": (18.0, 54.0, 73.0, 136.0),
    "united kingdom": (49.5, 61.5, -9.0, 2.5),
    "uk": (49.5, 61.5, -9.0, 2.5),
    "germany": (47.0, 55.5, 5.5, 15.5),
    "france": (41.0, 51.5, -5.5, 10.0),
    "italy": (35.0, 47.5, 6.5, 19.0),
    "spain": (27.5, 44.0, -18.5, 5.0),
    "canada": (41.5, 84.0, -142.0, -52.0),
    "japan": (24.0, 46.0, 122.0, 154.0),
    "south korea": (33.0, 39.0, 124.0, 132.0),
    "korea": (33.0, 43.0, 124.0, 132.0),
    "australia": (-44.5, -9.5, 112.0, 155.0),
    "new zealand": (-48.0, -33.5, 165.0, 179.5),
    "brazil": (-34.5, 6.0, -74.5, -34.0),
    "india": (6.0, 36.5, 68.0, 98.0),
    "netherlands": (50.5, 54.0, 3.0, 7.5),
    "belgium": (49.3, 51.6, 2.4, 6.6),
    "switzerland": (45.7, 48.0, 5.8, 10.7),
    "austria": (46.2, 49.2, 9.4, 17.3),
    "sweden": (55.0, 69.5, 10.5, 24.5),
    "norway": (57.5, 72.0, 4.0, 31.5),
    "denmark": (54.4, 58.0, 7.8, 15.5),
    "finland": (59.5, 70.5, 19.5, 32.0),
    "poland": (48.8, 55.0, 14.0, 24.5),
    "ireland": (51.3, 55.6, -10.8, -5.8),
    "portugal": (32.0, 42.3, -31.5, -6.0),
    "greece": (34.5, 42.0, 19.0, 30.0),
    "czech republic": (48.4, 51.2, 12.0, 19.0),
    "czechia": (48.4, 51.2, 12.0, 19.0),
    "russia": (41.0, 82.0, 19.0, 180.0),
    "israel": (29.4, 33.5, 34.1, 36.0),
    "turkey": (35.5, 42.3, 25.5, 45.0),
    "saudi arabia": (16.0, 32.5, 34.0, 56.0),
    "iran": (24.5, 40.0, 43.8, 63.6),
    "egypt": (21.5, 32.0, 24.5, 37.5),
    "south africa": (-35.5, -22.0, 16.0, 33.5),
    "kenya": (-5.0, 5.5, 33.5, 42.0),
    "nigeria": (4.0, 14.0, 2.5, 15.0),
    "mexico": (14.0, 33.0, -118.5, -86.5),
    "argentina": (-55.5, -21.5, -74.0, -53.0),
    "chile": (-56.0, -17.0, -76.0, -66.0),
    "colombia": (-4.5, 13.0, -79.5, -66.5),
    "peru": (-18.5, 0.5, -81.5, -68.5),
    "singapore": (1.1, 1.6, 103.5, 104.2),
    "taiwan": (21.8, 25.5, 119.5, 122.2),
    "thailand": (5.5, 20.6, 97.2, 105.8),
    "vietnam": (8.3, 23.6, 102.0, 109.6),
    "malaysia": (0.8, 7.6, 99.5, 119.5),
    "indonesia": (-11.5, 6.5, 94.5, 141.5),
    "philippines": (4.5, 21.5, 116.5, 127.0),
    "pakistan": (23.5, 37.2, 60.8, 77.8),
    "bangladesh": (20.5, 26.8, 88.0, 92.8),
    "iceland": (63.2, 66.7, -24.8, -13.2),
    "antarctica": (-90.0, -60.0, -180.0, 180.0),
}


def is_pseudo_missing(value) -> bool:
    """Return True if value is empty or a known repository placeholder."""
    if value is None:
        return True
    norm = str(value).strip().lower()
    if norm in PSEUDO_MISSING_TOKENS:
        return True
    if norm.startswith("missing:") or norm.startswith("not "):
        if norm in PSEUDO_MISSING_TOKENS or any(
            norm.startswith(p)
            for p in ("missing:", "not applicable", "not collected", "not provided", "not available")
        ):
            return True
    return False


def compute_shannon_entropy(values: list) -> float:
    """Compute Shannon entropy (bits) of valid lexical labels."""
    clean = [str(v).strip() for v in values if not is_pseudo_missing(v)]
    if not clean:
        return 0.0
    counts = Counter(clean)
    total = len(clean)
    entropy = 0.0
    for cnt in counts.values():
        p = cnt / total
        if p > 0:
            entropy -= p * math.log2(p)
    return round(entropy, 4)


def _parse_float(val):
    if is_pseudo_missing(val):
        return None
    try:
        return float(str(val).strip())
    except ValueError:
        return None


def check_geo_consistency(country: str, lat, lon) -> str:
    """Verify whether declared country matches latitude/longitude coordinates."""
    lat_f = _parse_float(lat)
    lon_f = _parse_float(lon)
    if lat_f is None or lon_f is None:
        return "missing_coords"
    if not (-90.0 <= lat_f <= 90.0 and -180.0 <= lon_f <= 180.0):
        return "inconsistent"
    if is_pseudo_missing(country):
        return "missing_country"

    # Extract primary country prefix before ':'
    base_country = str(country).split(":")[0].strip().lower()
    if abs(lat_f) < 1e-6 and abs(lon_f) < 1e-6:
        # Null Island (0, 0) in Atlantic Ocean is almost always a default placeholder
        return "inconsistent"

    bbox = COUNTRY_BBOXES.get(base_country)
    if not bbox:
        return "unmapped_country"

    lat_min, lat_max, lon_min, lon_max = bbox
    if lat_min <= lat_f <= lat_max and lon_min <= lon_f <= lon_max:
        return "consistent"
    return "inconsistent"


def _parse_iso_date_bound(raw: str, take_end: bool = False):
    """Parse YYYY, YYYY-MM, YYYY-MM-DD, or start/end interval into a date object."""
    if is_pseudo_missing(raw):
        return None
    text = str(raw).strip()
    if "/" in text:
        parts = [p.strip() for p in text.split("/") if p.strip()]
        if not parts:
            return None
        text = parts[-1] if take_end else parts[0]

    # Strip time portion if present
    text = text.split("T")[0].strip()

    m_full = re.fullmatch(r"(\d{4})-(\d{2})-(\d{2})", text)
    if m_full:
        try:
            return date(int(m_full.group(1)), int(m_full.group(2)), int(m_full.group(3)))
        except ValueError:
            return None
    m_ym = re.fullmatch(r"(\d{4})-(\d{2})", text)
    if m_ym:
        try:
            return date(int(m_ym.group(1)), int(m_ym.group(2)), 1)
        except ValueError:
            return None
    m_y = re.fullmatch(r"(\d{4})", text)
    if m_y:
        try:
            return date(int(m_y.group(1)), 1, 1)
        except ValueError:
            return None
    return None


def classify_date_format(raw: str) -> str:
    """Classify the syntactic granularity/format of a date string."""
    if is_pseudo_missing(raw):
        return "missing"
    text = str(raw).strip()
    if "/" in text:
        return "interval"
    t = text.split("T")[0]
    if re.fullmatch(r"\d{4}-\d{2}-\d{2}", t):
        return "YYYY-MM-DD"
    if re.fullmatch(r"\d{4}-\d{2}", t):
        return "YYYY-MM"
    if re.fullmatch(r"\d{4}", t):
        return "YYYY"
    return "non_ISO"


def check_temporal_consistency(collection_date: str, first_public: str) -> str:
    """Check whether collection_date precedes first_public and is within plausible bounds."""
    if is_pseudo_missing(collection_date):
        return "missing"
    col_start = _parse_iso_date_bound(collection_date, take_end=False)
    if col_start is None:
        return "unparseable"
    if col_start.year < 1990 or col_start.year > 2026:
        return "implausible"
    pub_dt = _parse_iso_date_bound(first_public, take_end=False)
    if pub_dt is None:
        return "valid_no_pubdate"
    if col_start > pub_dt:
        return "inverted"
    return "valid"


def audit_tier1_records(records: list) -> dict:
    """Run 3-axis Tier 1 metadata audit across normalized ENA/BioSample records."""
    n = len(records)
    if n == 0:
        return {"total_samples": 0}

    # MIxS-MIMS 12-field proxy mapping for ENA read_run / BioSample schema
    mixs_12_map = {
        "collection_date": lambda r: r.get("collection_date", ""),
        "geo_loc_name": lambda r: r.get("country", ""),
        "lat_lon": lambda r: f"{r.get('lat', '')} {r.get('lon', '')}".strip()
        if (not is_pseudo_missing(r.get("lat")) and not is_pseudo_missing(r.get("lon")))
        else (r.get("lat", "") or r.get("lon", "")),
        "env_broad_scale": lambda r: r.get("environment_biome", ""),
        "env_local_scale": lambda r: r.get("environment_feature", ""),
        "env_medium": lambda r: r.get("environment_material", ""),
        "host": lambda r: r.get("host", ""),
        "host_sex": lambda r: r.get("host_sex", ""),
        "host_body_site": lambda r: r.get("host_body_site", ""),
        "host_status_or_disease": lambda r: (
            r.get("disease") if not is_pseudo_missing(r.get("disease")) else r.get("host_status", "")
        ),
        "instrument_platform": lambda r: r.get("instrument_platform", ""),
        "library_strategy": lambda r: r.get("library_strategy", ""),
    }

    def compute_mixs_stats(subset: list) -> dict:
        m = len(subset)
        out = {}
        for field, getter in mixs_12_map.items():
            valid = 0
            pseudo = 0
            absent = 0
            for rec in subset:
                raw = getter(rec)
                if raw is None or str(raw).strip() == "":
                    absent += 1
                elif is_pseudo_missing(raw):
                    pseudo += 1
                else:
                    valid += 1
            out[field] = {
                "valid_count": valid,
                "valid_pct": round(100.0 * valid / m, 2),
                "pseudo_missing_count": pseudo,
                "pseudo_missing_pct": round(100.0 * pseudo / m, 2),
                "absent_count": absent,
                "absent_pct": round(100.0 * absent / m, 2),
            }
        out["mean_valid_pct"] = round(
            statistics.mean(v["valid_pct"] for k, v in out.items() if isinstance(v, dict)), 2
        )
        return out

    mixs_overall = compute_mixs_stats(records)
    by_cohort = defaultdict(list)
    for rec in records:
        by_cohort[rec.get("cohort_group", "unknown")].append(rec)
    mixs_by_cohort = {cg: compute_mixs_stats(sub) for cg, sub in sorted(by_cohort.items())}

    # Axis 2: Lexical / format entropy
    lexical_targets = {
        "host_sex": [r.get("host_sex", "") for r in records],
        "host_body_site": [r.get("host_body_site", "") for r in records],
        "disease": [r.get("disease", "") for r in records],
        "host_status": [r.get("host_status", "") for r in records],
        "country": [r.get("country", "") for r in records],
        "environment_biome": [r.get("environment_biome", "") for r in records],
        "environment_material": [r.get("environment_material", "") for r in records],
        "collection_date_format": [
            classify_date_format(r.get("collection_date", ""))
            for r in records
            if not is_pseudo_missing(r.get("collection_date", ""))
        ],
    }
    lexical_entropy = {}
    for concept, vals in lexical_targets.items():
        clean = [str(v).strip() for v in vals if not is_pseudo_missing(v)]
        counts = Counter(clean)
        lexical_entropy[concept] = {
            "non_missing_count": len(clean),
            "unique_variants": len(counts),
            "shannon_entropy": compute_shannon_entropy(clean),
            "top_variants": counts.most_common(10),
        }

    # Axis 3: Geographic & temporal consistency
    geo_counts = Counter()
    geo_examples = []
    temp_counts = Counter()
    lag_days = []
    temp_examples = []

    for rec in records:
        g_status = check_geo_consistency(rec.get("country", ""), rec.get("lat", ""), rec.get("lon", ""))
        geo_counts[g_status] += 1
        if g_status == "inconsistent" and len(geo_examples) < 15:
            geo_examples.append(
                {
                    "sample_accession": rec.get("sample_accession"),
                    "study_accession": rec.get("study_accession"),
                    "country": rec.get("country"),
                    "lat": rec.get("lat"),
                    "lon": rec.get("lon"),
                }
            )

        t_status = check_temporal_consistency(
            rec.get("collection_date", ""), rec.get("first_public", "")
        )
        temp_counts[t_status] += 1
        if t_status == "valid":
            c_dt = _parse_iso_date_bound(rec.get("collection_date", ""), take_end=False)
            p_dt = _parse_iso_date_bound(rec.get("first_public", ""), take_end=False)
            if c_dt and p_dt:
                lag_days.append((p_dt - c_dt).days)
        elif t_status in ("inverted", "implausible") and len(temp_examples) < 15:
            temp_examples.append(
                {
                    "sample_accession": rec.get("sample_accession"),
                    "study_accession": rec.get("study_accession"),
                    "collection_date": rec.get("collection_date"),
                    "first_public": rec.get("first_public"),
                    "status": t_status,
                }
            )

    geo_evaluable = geo_counts["consistent"] + geo_counts["inconsistent"]
    temp_evaluable = temp_counts["valid"] + temp_counts["inverted"] + temp_counts["implausible"]

    return {
        "total_samples": n,
        "total_bioprojects": len(set(r.get("study_accession", "") for r in records if r.get("study_accession"))),
        "cohort_breakdown": {k: len(v) for k, v in sorted(by_cohort.items())},
        "mixs_12_compliance": mixs_overall,
        "mixs_12_by_cohort": mixs_by_cohort,
        "lexical_entropy": lexical_entropy,
        "geo_consistency": {
            "counts": dict(geo_counts),
            "evaluable_count": geo_evaluable,
            "inconsistent_pct_of_evaluable": (
                round(100.0 * geo_counts["inconsistent"] / geo_evaluable, 2) if geo_evaluable else 0.0
            ),
            "examples": geo_examples,
        },
        "temporal_consistency": {
            "counts": dict(temp_counts),
            "evaluable_count": temp_evaluable,
            "inverted_pct_of_evaluable": (
                round(100.0 * temp_counts["inverted"] / temp_evaluable, 2) if temp_evaluable else 0.0
            ),
            "submission_lag_days_median": round(statistics.median(lag_days), 1) if lag_days else None,
            "submission_lag_days_mean": round(statistics.mean(lag_days), 1) if lag_days else None,
            "examples": temp_examples,
        },
    }


def parse_ena_paired_urls(row: dict) -> dict:
    """Extract R1/R2 HTTPS URLs and MD5 hashes from an ENA read_run row."""
    ftp_parts = [p.strip() for p in str(row.get("fastq_ftp", "")).split(";") if p.strip()]
    md5_parts = [p.strip() for p in str(row.get("fastq_md5", "")).split(";") if p.strip()]

    r1_ftp = ""
    r2_ftp = ""
    r1_md5 = ""
    r2_md5 = ""

    # Match _1.fastq.gz / _2.fastq.gz explicitly when available
    for idx, fpath in enumerate(ftp_parts):
        md5_val = md5_parts[idx] if idx < len(md5_parts) else ""
        if fpath.endswith("_1.fastq.gz"):
            r1_ftp, r1_md5 = fpath, md5_val
        elif fpath.endswith("_2.fastq.gz"):
            r2_ftp, r2_md5 = fpath, md5_val

    if not (r1_ftp and r2_ftp) and len(ftp_parts) >= 2:
        r1_ftp = ftp_parts[0]
        r2_ftp = ftp_parts[1]
        r1_md5 = md5_parts[0] if len(md5_parts) > 0 else ""
        r2_md5 = md5_parts[1] if len(md5_parts) > 1 else ""

    def to_https(p: str) -> str:
        if not p:
            return ""
        if p.startswith("https://") or p.startswith("http://"):
            return p
        return f"https://{p}"

    return {
        "run_accession": str(row.get("run_accession", "")).strip(),
        "sample_accession": str(row.get("sample_accession", "")).strip(),
        "r1_url": to_https(r1_ftp),
        "r2_url": to_https(r2_ftp),
        "r1_md5": r1_md5,
        "r2_md5": r2_md5,
    }


def write_qiime2_manifest(sample_rows: list, manifest_path: Path) -> Path:
    """Write a QIIME 2 PairedEndFastqManifestPhred33v2 TSV manifest."""
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    with manifest_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["sample-id", "forward-absolute-filepath", "reverse-absolute-filepath"])
        for row in sorted(sample_rows, key=lambda x: x["sample_id"]):
            writer.writerow([row["sample_id"], row["r1_path"], row["r2_path"]])
    return manifest_path


def build_tier2_conditions(bioproject: str, biosamples: list) -> dict:
    """Build M0 (Raw), M1 (Rule-Normalized), and M2 (Confounder-Adjusted) tables for Tier 2."""
    m0_rows = []
    m1_rows = []
    m2_rows = []

    # Pre-pass to compute cohort median BMI (used for sensitivity imputation in M2)
    valid_bmis = []
    for s in biosamples:
        attrs = s.get("attributes", {})
        raw_bmi = attrs.get("host_body_mass_index") or attrs.get("body_mass_index") or ""
        bmi_f = _parse_float(raw_bmi)
        if bmi_f is not None and 5.0 <= bmi_f <= 80.0:
            valid_bmis.append(bmi_f)
    median_bmi = round(statistics.median(valid_bmis), 2) if valid_bmis else None

    for s in biosamples:
        acc = s.get("sample_accession", "")
        run_acc = s.get("run_accession", "")
        title = s.get("title", "")
        attrs = s.get("attributes", {})

        # M0 (Raw): preserves unmodified repository values & standard MIxS lookups
        m0 = {
            "sample-id": acc,
            "run_accession": run_acc,
            "sample_title": title,
            "raw_host_disease": attrs.get("host_disease", ""),
            "raw_host_genotype": attrs.get("host_genotype", ""),
            "raw_host_age": attrs.get("host_age", ""),
            "raw_age": attrs.get("age", ""),
            "raw_host_sex": attrs.get("host_sex", ""),
            "raw_sex": attrs.get("sex", ""),
            "raw_host_bmi": attrs.get("host_body_mass_index", ""),
            "raw_body_mass_index": attrs.get("body_mass_index", ""),
            "raw_collection_date": attrs.get("collection_date", ""),
            "raw_geo_loc_name": attrs.get("geo_loc_name", ""),
            "raw_env_broad_scale": attrs.get("env_broad_scale", ""),
        }
        m0_rows.append(m0)

        # M1 (Rule-Normalized): harmonizes attribute aliases, resolves group, flags violations
        if bioproject == "PRJEB34168":
            submitter_id = attrs.get("Submitter Id") or attrs.get("sample_name") or title
            if str(submitter_id).lower().startswith("ms"):
                disease_group = "MS"
            elif str(submitter_id).lower().startswith("healthy"):
                disease_group = "Healthy"
            else:
                disease_group = "NA"
            raw_age = attrs.get("host_age") or attrs.get("age") or ""
            raw_sex = attrs.get("host_sex") or attrs.get("sex") or ""
            raw_bmi = attrs.get("host_body_mass_index") or attrs.get("body_mass_index") or ""
            lat_val = attrs.get("geographic location (latitude)", "")
            lon_val = attrs.get("geographic location (longitude)", "")
            lat_lon = f"{lat_val} {lon_val}".strip() if (lat_val and lon_val) else "NA"
            envo_violation = False
            schema_issues = [
                "missing_standard_host_disease",
                "nonstandard_ena_attribute_names",
            ]
            if is_pseudo_missing(raw_bmi):
                schema_issues.append("missing_bmi")
        elif bioproject == "PRJNA642975":
            raw_gt = attrs.get("host_genotype", "").strip()
            disease_group = raw_gt if raw_gt in ("ASD", "NT") else "NA"
            raw_age = attrs.get("host_age", "")
            raw_sex = attrs.get("host_sex", "")
            raw_bmi = ""
            lat_lon = attrs.get("lat_lon", "NA")
            env_broad = str(attrs.get("env_broad_scale", "")).strip().lower()
            envo_violation = env_broad in ("asia", "china", "europe", "usa", "biological sample")
            schema_issues = ["group_misfiled_in_host_genotype"]
            if envo_violation:
                schema_issues.append("envo_semantic_violation")
            if any(is_pseudo_missing(attrs.get(k)) for k in ("cultivar", "ecotype", "isolate", "isol_growth_condt")):
                schema_issues.append("pseudo_missing_placeholder_columns")
        else:
            disease_group = attrs.get("host_disease") or attrs.get("Group") or "NA"
            raw_age = attrs.get("host_age") or attrs.get("age") or ""
            raw_sex = attrs.get("host_sex") or attrs.get("sex") or ""
            raw_bmi = attrs.get("host_body_mass_index") or attrs.get("body_mass_index") or ""
            lat_lon = attrs.get("lat_lon", "NA")
            envo_violation = False
            schema_issues = []

        age_num = _parse_float(raw_age)
        bmi_num = _parse_float(raw_bmi)
        sex_norm = str(raw_sex).strip().lower()
        if sex_norm in ("f", "female"):
            sex_norm = "female"
        elif sex_norm in ("m", "male"):
            sex_norm = "male"
        else:
            sex_norm = "NA"

        col_date = str(attrs.get("collection_date", "")).strip()
        col_date_norm = "NA" if is_pseudo_missing(col_date) else col_date
        col_year = col_date_norm[:4] if re.match(r"^\d{4}", col_date_norm) else "NA"
        col_batch = col_date_norm[:7] if re.match(r"^\d{4}-\d{2}", col_date_norm) else col_year

        m1 = {
            "sample-id": acc,
            "run_accession": run_acc,
            "bioproject": bioproject,
            "disease_group": disease_group,
            "host_age": f"{age_num:g}" if age_num is not None else "NA",
            "host_sex": sex_norm,
            "host_bmi": f"{bmi_num:g}" if bmi_num is not None else "NA",
            "collection_date": col_date_norm,
            "geo_loc_name": str(attrs.get("geo_loc_name", "NA")).strip() or "NA",
            "lat_lon": lat_lon,
            "envo_semantic_violation": envo_violation,
            "schema_issues_detected": ";".join(schema_issues),
        }
        m1_rows.append(m1)

        # M2 (Confounder-Adjusted): analysis-ready covariate columns + explicit dropout indicator
        if bioproject == "PRJEB34168":
            complete_case = (
                disease_group != "NA"
                and age_num is not None
                and sex_norm != "NA"
                and bmi_num is not None
            )
            bmi_imp = bmi_num if bmi_num is not None else median_bmi
        else:
            complete_case = disease_group != "NA" and age_num is not None and sex_norm != "NA"
            bmi_imp = None

        m2 = {
            "sample-id": acc,
            "run_accession": run_acc,
            "bioproject": bioproject,
            "disease_group": disease_group,
            "case_binary": 1 if disease_group in ("MS", "ASD", "RTT") else (0 if disease_group in ("Healthy", "NT", "Control") else "NA"),
            "host_age": f"{age_num:g}" if age_num is not None else "NA",
            "host_sex": sex_norm,
            "host_bmi": f"{bmi_num:g}" if bmi_num is not None else "NA",
            "host_bmi_imputed": f"{bmi_imp:g}" if bmi_imp is not None else "NA",
            "collection_year": col_year,
            "collection_batch": col_batch,
            "complete_case_all_confounders": complete_case,
        }
        m2_rows.append(m2)

    complete_cnt = sum(1 for r in m2_rows if r["complete_case_all_confounders"])
    summary = {
        "bioproject": bioproject,
        "total_samples": len(biosamples),
        "m0_valid_host_disease_count": sum(1 for r in m0_rows if not is_pseudo_missing(r["raw_host_disease"])),
        "m1_recovered_group_counts": dict(Counter(r["disease_group"] for r in m1_rows)),
        "m2_complete_case_count": complete_cnt,
        "m2_complete_case_dropout_count": len(biosamples) - complete_cnt,
        "m2_complete_case_dropout_pct": round(100.0 * (len(biosamples) - complete_cnt) / len(biosamples), 2)
        if biosamples
        else 0.0,
        "median_bmi_for_imputation": median_bmi,
    }
    return {
        "M0_raw": m0_rows,
        "M1_normalized": m1_rows,
        "M2_confounder_adjusted": m2_rows,
        "summary": summary,
    }


def _http_get(url: str, timeout: int = 25) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:
            if attempt == 2:
                raise exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET failed: {url}")


def fetch_tier2_biosamples_live(bioproject: str) -> list:
    """Retrieve paired ENA run mapping and NCBI BioSample XML attributes for a Tier 2 BioProject."""
    ena_url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?"
        + urllib.parse.urlencode(
            {
                "accession": bioproject,
                "result": "read_run",
                "fields": "sample_accession,run_accession,sample_alias,sample_title",
                "format": "json",
            }
        )
    )
    ena_rows = json.loads(_http_get(ena_url).decode("utf-8"))
    sample_to_run = {r["sample_accession"]: r["run_accession"] for r in ena_rows if r.get("sample_accession")}

    bp_res = json.loads(
        _http_get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
            + urllib.parse.urlencode(
                {"db": "bioproject", "term": f"{bioproject}[Project Accession]", "retmode": "json"}
            )
        ).decode("utf-8")
    )
    bp_ids = bp_res.get("esearchresult", {}).get("idlist", [])
    time.sleep(0.35)
    el_res = json.loads(
        _http_get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?"
            + urllib.parse.urlencode(
                {"dbfrom": "bioproject", "db": "biosample", "id": bp_ids[0], "retmode": "json"}
            )
        ).decode("utf-8")
    )
    bs_ids = sorted(
        set(
            str(x)
            for ls in el_res.get("linksets", [])
            for ldb in ls.get("linksetdbs", [])
            if ldb.get("dbto") == "biosample"
            for x in ldb.get("links", [])
        )
    )
    time.sleep(0.35)
    xml_bytes = _http_get(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        + urllib.parse.urlencode({"db": "biosample", "id": ",".join(bs_ids), "retmode": "xml"}),
        timeout=35,
    )
    root = ET.fromstring(xml_bytes)

    biosamples = []
    for bs in root.findall(".//BioSample"):
        acc = bs.attrib.get("accession", "")
        if acc not in sample_to_run:
            continue
        title_el = bs.find(".//Description/Title")
        title = title_el.text.strip() if (title_el is not None and title_el.text) else ""
        attrs = {}
        for attr in bs.findall(".//Attributes/Attribute"):
            name = (
                attr.attrib.get("harmonized_name")
                or attr.attrib.get("attribute_name")
                or attr.attrib.get("display_name")
                or ""
            ).strip()
            if name:
                attrs[name] = (attr.text or "").strip()
        biosamples.append(
            {
                "sample_accession": acc,
                "run_accession": sample_to_run[acc],
                "title": title,
                "attributes": attrs,
            }
        )
    biosamples.sort(key=lambda x: x["sample_accession"])
    return biosamples


def _write_tsv(rows: list, out_path: Path):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def run_tier1_audit(jsonl_path: Path, results_dir: Path):
    """Execute Tier 1 metadata audit and export JSON + CSV tables."""
    records = [
        json.loads(line)
        for line in jsonl_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    summary = audit_tier1_records(records)
    results_dir.mkdir(parents=True, exist_ok=True)

    (results_dir / "tier1_audit_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # Export flat MIxS-12 compliance CSV by cohort
    mixs_csv = results_dir / "tier1_mixs12_by_cohort.csv"
    with mixs_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["cohort", "field", "valid_pct", "pseudo_missing_pct", "absent_pct"])
        for field, vals in summary["mixs_12_compliance"].items():
            if isinstance(vals, dict):
                writer.writerow(
                    ["ALL", field, vals["valid_pct"], vals["pseudo_missing_pct"], vals["absent_pct"]]
                )
        for cohort, cdict in summary["mixs_12_by_cohort"].items():
            for field, vals in cdict.items():
                if isinstance(vals, dict):
                    writer.writerow(
                        [cohort, field, vals["valid_pct"], vals["pseudo_missing_pct"], vals["absent_pct"]]
                    )

    # Export lexical entropy CSV
    lex_csv = results_dir / "tier1_lexical_entropy.csv"
    with lex_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["concept", "non_missing_count", "unique_variants", "shannon_entropy_bits"])
        for concept, vals in summary["lexical_entropy"].items():
            writer.writerow(
                [concept, vals["non_missing_count"], vals["unique_variants"], vals["shannon_entropy"]]
            )

    print(
        f"[Tier 1 Audit] Audited {summary['total_samples']} BioSamples across "
        f"{summary['total_bioprojects']} BioProjects. Mean MIxS-12 valid: "
        f"{summary['mixs_12_compliance']['mean_valid_pct']}%",
        file=sys.stderr,
    )


def run_tier2_metadata_build(bioprojects: list, out_root: Path):
    """Fetch BioSample metadata for Tier 2 BioProjects and build M0/M1/M2 tables."""
    diff_summaries = {}
    for bp in bioprojects:
        print(f"[Tier 2 Metadata] Fetching live BioSample XML for {bp}...", file=sys.stderr, flush=True)
        biosamples = fetch_tier2_biosamples_live(bp)
        bp_dir = out_root / bp
        bp_dir.mkdir(parents=True, exist_ok=True)
        (bp_dir / "biosamples_raw.json").write_text(
            json.dumps(biosamples, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        built = build_tier2_conditions(bp, biosamples)
        _write_tsv(built["M0_raw"], bp_dir / "metadata_M0_raw.tsv")
        _write_tsv(built["M1_normalized"], bp_dir / "metadata_M1_normalized.tsv")
        _write_tsv(built["M2_confounder_adjusted"], bp_dir / "metadata_M2_confounder_adjusted.tsv")
        diff_summaries[bp] = built["summary"]
        print(f"[Tier 2 Metadata] {bp}: {json.dumps(built['summary'])}", file=sys.stderr, flush=True)
        time.sleep(0.4)

    (out_root / "tier2_metadata_diff_summary.json").write_text(
        json.dumps(diff_summaries, indent=2, ensure_ascii=False), encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description="Audit Tier 1 metadata and build Tier 2 M0/M1/M2 tables.")
    parser.add_argument("--run-tier1", action="store_true", help="Run Tier 1 audit on tier1_samples.jsonl")
    parser.add_argument("--run-tier2", action="store_true", help="Build Tier 2 M0/M1/M2 tables from NCBI/ENA")
    parser.add_argument(
        "--tier2-bioprojects",
        nargs="+",
        default=["PRJEB34168", "PRJNA642975"],
        help="Tier 2 BioProject accessions to process.",
    )
    parser.add_argument("--tier1-jsonl", type=Path, default=TIER1_JSONL)
    parser.add_argument("--results-dir", type=Path, default=RESULTS_DIR)
    parser.add_argument("--tier2-dir", type=Path, default=TIER2_META_DIR)
    args = parser.parse_args()

    if not args.run_tier1 and not args.run_tier2:
        args.run_tier1 = True
        args.run_tier2 = True

    if args.run_tier1:
        run_tier1_audit(args.tier1_jsonl, args.results_dir)
    if args.run_tier2:
        run_tier2_metadata_build(args.tier2_bioprojects, args.tier2_dir)


if __name__ == "__main__":
    main()
