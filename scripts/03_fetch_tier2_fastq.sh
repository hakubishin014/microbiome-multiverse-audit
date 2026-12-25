#!/usr/bin/env bash
# Download and MD5-verify Tier 2 paired-end 16S V4 FASTQ files directly from ENA HTTPS
# using bounded parallel streams (default 6 workers) with automatic MD5 cache reuse,
# and generate QIIME 2 PairedEndFastqManifestPhred33v2 TSV manifests.

set -euo pipefail

PROJECT_ROOT="${BIOINFO_PROJECT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
RAW_DIR="${PROJECT_ROOT}/data/raw_fastq"
META_DIR="${PROJECT_ROOT}/data/tier2_metadata"
LOG_DIR="${PROJECT_ROOT}/results/resource_logs"
WORKERS="${ENA_DOWNLOAD_WORKERS:-6}"

if [ "$#" -gt 0 ]; then
  BIOPROJECTS=("$@")
else
  BIOPROJECTS=("PRJEB34168" "PRJNA642975")
fi

mkdir -p "${RAW_DIR}" "${META_DIR}" "${LOG_DIR}"

python3 - "${PROJECT_ROOT}" "${WORKERS}" "${BIOPROJECTS[@]}" <<'PYEOF'
import concurrent.futures
import csv
import hashlib
import json
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

project_root = Path(sys.argv[1])
workers = max(1, min(12, int(sys.argv[2])))
bioprojects = sys.argv[3:]
raw_root = project_root / "data" / "raw_fastq"
meta_root = project_root / "data" / "tier2_metadata"
log_path = project_root / "results" / "resource_logs" / "tier2_download_log.json"

USER_AGENT = "MicrobiomeUncertaintyStudy/1.0 (mailto:research@example.org)"


def md5sum_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_and_verify(url: str, dest: Path, expected_md5: str) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and expected_md5 and md5sum_file(dest) == expected_md5:
        return {"status": "cached_ok", "bytes": dest.stat().st_size, "md5_ok": True}

    for attempt in range(3):
        cmd = [
            "curl",
            "-fsSL",
            "-C",
            "-",
            "--retry",
            "3",
            "--retry-delay",
            "2",
            "--connect-timeout",
            "20",
            "--max-time",
            "300",
            "-o",
            str(dest),
            url,
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode == 0 and dest.is_file():
            actual = md5sum_file(dest)
            if not expected_md5 or actual == expected_md5:
                return {"status": "downloaded_ok", "bytes": dest.stat().st_size, "md5_ok": True}
            dest.unlink(missing_ok=True)
        time.sleep(1.5 * (attempt + 1))

    raise RuntimeError(f"Failed download or MD5 verification for {url} -> {dest}")


def parse_paired(row: dict) -> dict:
    ftps = [p.strip() for p in str(row.get("fastq_ftp", "")).split(";") if p.strip()]
    md5s = [p.strip() for p in str(row.get("fastq_md5", "")).split(";") if p.strip()]
    r1_url = r2_url = r1_md5 = r2_md5 = ""
    for i, fp in enumerate(ftps):
        m = md5s[i] if i < len(md5s) else ""
        if fp.endswith("_1.fastq.gz"):
            r1_url, r1_md5 = f"https://{fp}", m
        elif fp.endswith("_2.fastq.gz"):
            r2_url, r2_md5 = f"https://{fp}", m
    if not (r1_url and r2_url) and len(ftps) >= 2:
        r1_url = f"https://{ftps[0]}"
        r2_url = f"https://{ftps[1]}"
        r1_md5 = md5s[0] if len(md5s) > 0 else ""
        r2_md5 = md5s[1] if len(md5s) > 1 else ""
    return {
        "sample_accession": row["sample_accession"].strip(),
        "run_accession": row["run_accession"].strip(),
        "r1_url": r1_url,
        "r2_url": r2_url,
        "r1_md5": r1_md5,
        "r2_md5": r2_md5,
    }


def fetch_sample_pair(row: dict, bp_raw_dir: Path) -> dict:
    p = parse_paired(row)
    r1_dest = bp_raw_dir / Path(p["r1_url"]).name
    r2_dest = bp_raw_dir / Path(p["r2_url"]).name
    res1 = download_and_verify(p["r1_url"], r1_dest, p["r1_md5"])
    res2 = download_and_verify(p["r2_url"], r2_dest, p["r2_md5"])
    return {
        "sample-id": p["sample_accession"],
        "forward-absolute-filepath": str(r1_dest.resolve()),
        "reverse-absolute-filepath": str(r2_dest.resolve()),
        "bytes": res1["bytes"] + res2["bytes"],
        "md5_ok": int(res1["md5_ok"]) + int(res2["md5_ok"]),
        "cached": int(res1["status"] == "cached_ok") + int(res2["status"] == "cached_ok"),
    }


summary = {}
t0_all = time.time()

for bp in bioprojects:
    t0 = time.time()
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?"
        + urllib.parse.urlencode(
            {
                "accession": bp,
                "result": "read_run",
                "fields": "sample_accession,run_accession,fastq_ftp,fastq_md5,fastq_bytes,read_count",
                "format": "json",
            }
        )
    )
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=30) as resp:
        rows = json.loads(resp.read().decode("utf-8"))

    bp_raw_dir = raw_root / bp
    bp_meta_dir = meta_root / bp
    bp_raw_dir.mkdir(parents=True, exist_ok=True)
    bp_meta_dir.mkdir(parents=True, exist_ok=True)

    manifest_rows = []
    total_bytes = 0
    md5_verified_files = 0
    cached_files = 0

    print(
        f"[Tier 2 FASTQ] {bp}: downloading {len(rows)} paired-end runs with {workers} workers...",
        file=sys.stderr,
        flush=True,
    )
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(fetch_sample_pair, row, bp_raw_dir) for row in sorted(rows, key=lambda r: r["sample_accession"])]
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            done += 1
            total_bytes += res["bytes"]
            md5_verified_files += res["md5_ok"]
            cached_files += res["cached"]
            manifest_rows.append(
                {
                    "sample-id": res["sample-id"],
                    "forward-absolute-filepath": res["forward-absolute-filepath"],
                    "reverse-absolute-filepath": res["reverse-absolute-filepath"],
                }
            )
            if done % 10 == 0 or done == len(rows):
                print(
                    f"  [{bp}] {done}/{len(rows)} samples verified ({round(total_bytes / (1024**3), 3)} GB, cached={cached_files})",
                    file=sys.stderr,
                    flush=True,
                )

    manifest_rows.sort(key=lambda r: r["sample-id"])
    manifest_path = bp_meta_dir / "manifest_pe33.tsv"
    with manifest_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sample-id", "forward-absolute-filepath", "reverse-absolute-filepath"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(manifest_rows)

    summary[bp] = {
        "samples_downloaded": len(manifest_rows),
        "fastq_files_verified": md5_verified_files,
        "cached_files": cached_files,
        "total_bytes": total_bytes,
        "total_gb": round(total_bytes / (1024 ** 3), 3),
        "elapsed_sec": round(time.time() - t0, 1),
        "manifest_path": str(manifest_path),
    }

log_payload = {
    "elapsed_total_sec": round(time.time() - t0_all, 1),
    "bioprojects": summary,
}
log_path.write_text(json.dumps(log_payload, indent=2, ensure_ascii=False), encoding="utf-8")
print(json.dumps(log_payload, indent=2, ensure_ascii=False))
PYEOF
