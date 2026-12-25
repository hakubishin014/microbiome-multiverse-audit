#!/usr/bin/env python3
"""Fetch Tier 1 public 16S rRNA amplicon BioSample metadata from ENA Portal API.

Retrieves stratified human gut, human non-gut, soil, and marine/aquatic Illumina
amplicon runs, normalizes schema fields, deduplicates by BioSample accession,
and writes JSONL, TSV, and summary metadata snapshots to data/tier1_metadata/.
"""

import argparse
import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

WORKSPACE_DIR = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
DEFAULT_OUT_DIR = WORKSPACE_DIR / "data" / "tier1_metadata"
USER_AGENT = "MicrobiomeUncertaintyStudy/1.0 (mailto:research@example.org)"

ENA_FIELDS = [
    "sample_accession",
    "secondary_sample_accession",
    "study_accession",
    "run_accession",
    "scientific_name",
    "tax_id",
    "collection_date",
    "first_public",
    "country",
    "lat",
    "lon",
    "host",
    "host_sex",
    "host_body_site",
    "host_status",
    "disease",
    "environment_biome",
    "environment_feature",
    "environment_material",
    "instrument_platform",
    "instrument_model",
    "library_layout",
    "library_strategy",
    "read_count",
    "base_count",
    "fastq_bytes",
]

COHORT_QUERIES = {
    "human_gut": (
        'tax_eq(408170) AND library_strategy="AMPLICON" AND instrument_platform="ILLUMINA"'
    ),
    "human_non_gut": (
        '(tax_eq(447426) OR tax_eq(539655) OR tax_eq(1632839)) '
        'AND library_strategy="AMPLICON" AND instrument_platform="ILLUMINA"'
    ),
    "soil": (
        'tax_eq(410658) AND library_strategy="AMPLICON" AND instrument_platform="ILLUMINA"'
    ),
    "aquatic": (
        '(tax_eq(408172) OR tax_eq(449393)) '
        'AND library_strategy="AMPLICON" AND instrument_platform="ILLUMINA"'
    ),
}

OUTPUT_COLUMNS = [
    "sample_accession",
    "study_accession",
    "run_accession",
    "cohort_group",
    "scientific_name",
    "tax_id",
    "collection_date",
    "first_public",
    "country",
    "lat",
    "lon",
    "host",
    "host_sex",
    "host_body_site",
    "host_status",
    "disease",
    "environment_biome",
    "environment_feature",
    "environment_material",
    "instrument_platform",
    "instrument_model",
    "library_layout",
    "library_strategy",
    "read_count",
    "fastq_bytes_total",
]


def parse_int(value) -> int:
    """Safely parse integer from string or numeric field."""
    try:
        return int(str(value).strip())
    except (ValueError, TypeError):
        return 0


def parse_fastq_bytes(value) -> int:
    """Sum semicolon-separated FASTQ byte sizes reported by ENA."""
    total = 0
    if not value:
        return 0
    for part in str(value).split(";"):
        part = part.strip()
        if part.isdigit():
            total += int(part)
    return total


def normalize_ena_record(raw_row: dict, cohort_group: str) -> dict:
    """Normalize a raw ENA read_run JSON object into a canonical Tier 1 record."""
    return {
        "sample_accession": str(raw_row.get("sample_accession", "")).strip(),
        "study_accession": str(raw_row.get("study_accession", "")).strip(),
        "run_accession": str(raw_row.get("run_accession", "")).strip(),
        "cohort_group": cohort_group,
        "scientific_name": str(raw_row.get("scientific_name", "")).strip(),
        "tax_id": str(raw_row.get("tax_id", "")).strip(),
        "collection_date": str(raw_row.get("collection_date", "")).strip(),
        "first_public": str(raw_row.get("first_public", "")).strip(),
        "country": str(raw_row.get("country", "")).strip(),
        "lat": str(raw_row.get("lat", "")).strip(),
        "lon": str(raw_row.get("lon", "")).strip(),
        "host": str(raw_row.get("host", "")).strip(),
        "host_sex": str(raw_row.get("host_sex", "")).strip(),
        "host_body_site": str(raw_row.get("host_body_site", "")).strip(),
        "host_status": str(raw_row.get("host_status", "")).strip(),
        "disease": str(raw_row.get("disease", "")).strip(),
        "environment_biome": str(raw_row.get("environment_biome", "")).strip(),
        "environment_feature": str(raw_row.get("environment_feature", "")).strip(),
        "environment_material": str(raw_row.get("environment_material", "")).strip(),
        "instrument_platform": str(raw_row.get("instrument_platform", "")).strip(),
        "instrument_model": str(raw_row.get("instrument_model", "")).strip(),
        "library_layout": str(raw_row.get("library_layout", "")).strip(),
        "library_strategy": str(raw_row.get("library_strategy", "")).strip(),
        "read_count": parse_int(raw_row.get("read_count", 0)),
        "fastq_bytes_total": parse_fastq_bytes(raw_row.get("fastq_bytes", "")),
    }


def _metadata_richness_score(rec: dict) -> tuple:
    """Rank duplicate runs for the same BioSample by populated metadata fields then read_count."""
    meta_keys = (
        "collection_date",
        "country",
        "lat",
        "lon",
        "host",
        "host_sex",
        "host_body_site",
        "host_status",
        "disease",
        "environment_biome",
        "environment_feature",
        "environment_material",
    )
    non_empty = sum(1 for k in meta_keys if str(rec.get(k, "")).strip() != "")
    return (non_empty, parse_int(rec.get("read_count", 0)))


def deduplicate_by_biosample(records: list) -> list:
    """Keep a single canonical record per unique BioSample accession."""
    best = {}
    for rec in records:
        acc = rec.get("sample_accession", "").strip()
        if not acc:
            continue
        if acc not in best or _metadata_richness_score(rec) > _metadata_richness_score(best[acc]):
            best[acc] = rec
    return sorted(best.values(), key=lambda r: (r["cohort_group"], r["sample_accession"]))


def fetch_ena_cohort(cohort_group: str, query: str, limit: int, timeout: int = 45) -> list:
    """Query ENA Portal API for a cohort stratum with polite retries."""
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/search?"
        + urllib.parse.urlencode(
            {
                "result": "read_run",
                "query": query,
                "fields": ",".join(ENA_FIELDS),
                "limit": limit,
                "format": "json",
            }
        )
    )
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read().decode("utf-8").strip()
                if not raw or not raw.startswith("["):
                    return []
                rows = json.loads(raw)
                return [normalize_ena_record(r, cohort_group) for r in rows]
        except Exception as exc:
            if attempt == 2:
                raise exc
            time.sleep(2.0 * (attempt + 1))
    return []


def write_tier1_outputs(records: list, out_dir: Path) -> tuple:
    """Write normalized Tier 1 records to JSONL and TSV files."""
    out_dir.mkdir(parents=True, exist_ok=True)
    jsonl_path = out_dir / "tier1_samples.jsonl"
    tsv_path = out_dir / "tier1_samples.tsv"

    with jsonl_path.open("w", encoding="utf-8") as jf:
        for rec in records:
            jf.write(json.dumps(rec, ensure_ascii=False) + "\n")

    with tsv_path.open("w", encoding="utf-8", newline="") as tf:
        writer = csv.DictWriter(tf, fieldnames=OUTPUT_COLUMNS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for rec in records:
            writer.writerow(rec)

    return jsonl_path, tsv_path


def main():
    parser = argparse.ArgumentParser(description="Fetch Tier 1 16S BioSample metadata from ENA.")
    parser.add_argument(
        "--out-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output directory for Tier 1 data."
    )
    parser.add_argument(
        "--human-gut-limit",
        type=int,
        default=4500,
        help="Max ENA runs to request for human_gut stratum.",
    )
    parser.add_argument(
        "--other-limit",
        type=int,
        default=1500,
        help="Max ENA runs to request per non-human-gut stratum.",
    )
    args = parser.parse_args()

    all_records = []
    cohort_raw_counts = {}
    for cohort, query in COHORT_QUERIES.items():
        lim = args.human_gut_limit if cohort == "human_gut" else args.other_limit
        print(f"[Tier 1] Fetching up to {lim} ENA runs for cohort '{cohort}'...", file=sys.stderr, flush=True)
        rows = fetch_ena_cohort(cohort, query, limit=lim)
        cohort_raw_counts[cohort] = len(rows)
        all_records.extend(rows)
        print(f"[Tier 1] Retrieved {len(rows)} rows for '{cohort}'", file=sys.stderr, flush=True)
        time.sleep(0.5)

    dedup = deduplicate_by_biosample(all_records)
    jsonl_path, tsv_path = write_tier1_outputs(dedup, args.out_dir)

    summary = {
        "raw_rows_fetched": len(all_records),
        "raw_counts_by_cohort": cohort_raw_counts,
        "unique_biosamples": len(dedup),
        "unique_bioprojects": len(set(r["study_accession"] for r in dedup if r["study_accession"])),
        "unique_biosamples_by_cohort": dict(Counter(r["cohort_group"] for r in dedup)),
        "jsonl_path": str(jsonl_path),
        "tsv_path": str(tsv_path),
    }
    summary_path = args.out_dir / "tier1_fetch_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
