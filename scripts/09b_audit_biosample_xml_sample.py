#!/usr/bin/env python3
"""Stratified native BioSample XML deep audit (n=400) & live BibTeX DOI verification.

Addresses Peer-Review Critiques:
1. Tier 1 ENA `read_run` vs. native BioSample XML `<SAMPLE_ATTRIBUTE>` gap:
   Draws a deterministic (seed=42) stratified random sample of 400 unique BioSamples
   (100 per ecological cohort: human_gut, human_non_gut, soil, aquatic) from the 8,783
   Tier 1 records, fetches native XML from EBI/ENA, and classifies disease/health,
   host_sex, and anthropometric/age attributes into 4 states:
     - `ena_indexed`
     - `canonical_mixs_xml`
     - `non_standard_xml_or_title`
     - `truly_absent_or_placeholder`
2. Programmatic Crossref / DOI Handle / EuropePMC verification of all BibTeX entries
   in `docs/references.bib` -> `results/reference_doi_audit.json`.
"""

from __future__ import annotations

import argparse
import json
import os
import random
import re
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
TIER1_JSONL = PROJECT_ROOT / "data" / "tier1_metadata" / "tier1_samples.jsonl"
BIB_PATH = PROJECT_ROOT / "docs" / "references.bib"
RESULTS_DIR = PROJECT_ROOT / "results"
USER_AGENT = "MicrobiomeMultiverseAudit/2.0 (mailto:research@microbiome-repro.org)"

PSEUDO_MISSING = {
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
}

CANONICAL_DISEASE_TAGS = {
    "host_disease",
    "host_status",
    "host_health_state",
    "health_state",
    "disease",
    "disease_stage",
    "host_disease_outcome",
    "host_disease_status",
    "host_status_or_disease",
}

NONSTANDARD_CLINICAL_TAGS = {
    "phenotype",
    "diagnosis",
    "clinical_diagnosis",
    "group",
    "study_group",
    "sample_group",
    "patient_group",
    "subject_group",
    "treatment_group",
    "case_control",
    "subject_status",
    "disease_group",
    "condition",
    "host_phenotype",
    "host_genotype",
    "cohort",
    "submitter_id",
    "sample_title",
}

CLINICAL_VALUE_KEYWORDS = re.compile(
    r"\b(healthy|control|normal|neurotypical|patient|case|disease|disorder|"
    r"asd|autism|ms|multiple\s+sclerosis|crohn|colitis|ibd|ibs|ulcerative|"
    r"cancer|carcinoma|adenoma|crc|tumor|diabetes|t1d|t2d|obes|overweight|"
    r"asthma|allergy|atopic|eczema|dermatitis|psoriasis|caries|periodont|"
    r"gingivitis|infection|covid|sars|sepsis|cirrhosis|nafld|nash|parkinson|"
    r"alzheimer|depression|schizophrenia|dysbiosis|diarrhea|constipation)\b",
    re.IGNORECASE,
)

CANONICAL_SEX_TAGS = {"host_sex", "sex", "gender"}
AGE_BMI_TAGS = {
    "host_age",
    "age",
    "host_body_mass_index",
    "body_mass_index",
    "bmi",
    "host_bmi",
}


def is_placeholder(val: Optional[str]) -> bool:
    if val is None:
        return True
    s = str(val).strip().lower()
    if s in PSEUDO_MISSING:
        return True
    for p in (
        "missing:",
        "not applicable",
        "not collected",
        "not provided",
        "not available",
    ):
        if s.startswith(p):
            return True
    return False


def _norm_tag(tag: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", tag.strip().lower()).strip("_")


def extract_sample_elements(xml_text: str) -> List[ET.Element]:
    root = ET.fromstring(xml_text)
    if root.tag in ("SAMPLE", "BioSample"):
        return [root]
    samples = root.findall(".//SAMPLE")
    if not samples:
        samples = root.findall(".//BioSample")
    return samples


def classify_single_sample_element(
    sample_el: ET.Element, ena_disease: str = "", ena_sex: str = ""
) -> Dict:
    """Classify one <SAMPLE> or <BioSample> XML node across 4 metadata states."""
    accession = (
        sample_el.attrib.get("accession")
        or sample_el.findtext(".//PRIMARY_ID")
        or sample_el.findtext(".//EXT_ID[@type='biosample']")
        or ""
    )
    title = (sample_el.findtext("TITLE") or sample_el.findtext(".//Title") or "").strip()
    desc = (sample_el.findtext("DESCRIPTION") or "").strip()

    attrs: List[Tuple[str, str, str]] = []
    for attr in sample_el.findall(".//SAMPLE_ATTRIBUTE"):
        raw_t = (attr.findtext("TAG") or "").strip()
        val = (attr.findtext("VALUE") or "").strip()
        if raw_t:
            attrs.append((raw_t, _norm_tag(raw_t), val))
    for attr in sample_el.findall(".//Attribute"):
        raw_t = (
            attr.attrib.get("harmonized_name")
            or attr.attrib.get("attribute_name")
            or ""
        ).strip()
        val = (attr.text or "").strip()
        if raw_t:
            attrs.append((raw_t, _norm_tag(raw_t), val))

    # 1. Disease / Host Status 4-state classification
    if not is_placeholder(ena_disease):
        disease_state = "ena_indexed"
        matched_tag = "ena:disease"
    else:
        canonical_vals = [
            (rt, v) for rt, nt, v in attrs if nt in CANONICAL_DISEASE_TAGS
        ]
        valid_canonical = [(rt, v) for rt, v in canonical_vals if not is_placeholder(v)]
        if valid_canonical:
            disease_state = "canonical_mixs_xml"
            matched_tag = valid_canonical[0][0]
        else:
            buried_hit = None
            for rt, nt, v in attrs:
                if is_placeholder(v):
                    continue
                if nt in NONSTANDARD_CLINICAL_TAGS and (
                    CLINICAL_VALUE_KEYWORDS.search(v) or len(v) <= 32
                ):
                    if nt in {"submitter_id", "sample_title", "cohort"}:
                        if CLINICAL_VALUE_KEYWORDS.search(v):
                            buried_hit = f"attr:{rt}"
                            break
                    else:
                        buried_hit = f"attr:{rt}"
                        break
                elif CLINICAL_VALUE_KEYWORDS.search(v) and nt not in {
                    "scientific_name",
                    "env_broad_scale",
                    "env_local_scale",
                    "env_medium",
                    "host",
                    "geo_loc_name",
                    "project_name",
                    "investigation_type",
                }:
                    buried_hit = f"attr:{rt}"
                    break
            if not buried_hit and CLINICAL_VALUE_KEYWORDS.search(f"{title} {desc}"):
                buried_hit = "title_or_description"

            if buried_hit:
                disease_state = "non_standard_xml_or_title"
                matched_tag = buried_hit
            else:
                disease_state = "truly_absent_or_placeholder"
                matched_tag = (
                    f"placeholder:{canonical_vals[0][0]}" if canonical_vals else "none"
                )

    # 2. Host sex state
    if not is_placeholder(ena_sex):
        sex_state = "ena_indexed"
    else:
        valid_sex = [
            v for _, nt, v in attrs if nt in CANONICAL_SEX_TAGS and not is_placeholder(v)
        ]
        sex_state = "xml_only_unindexed" if valid_sex else "truly_absent_or_placeholder"

    # 3. Age or BMI presence in XML
    has_age_or_bmi = any(
        nt in AGE_BMI_TAGS and not is_placeholder(v) for _, nt, v in attrs
    )

    return {
        "accession": accession,
        "disease_state": disease_state,
        "matched_disease_source": matched_tag,
        "sex_state": sex_state,
        "has_valid_age_or_bmi_xml": has_age_or_bmi,
        "n_xml_attributes": len(attrs),
    }


def classify_biosample_xml(
    xml_text: str, ena_disease: str = "", ena_sex: str = ""
) -> Dict:
    """Parse single-sample XML text and return 4-state metadata classification."""
    els = extract_sample_elements(xml_text)
    if not els:
        return {
            "accession": "",
            "disease_state": "truly_absent_or_placeholder",
            "matched_disease_source": "empty_xml",
            "sex_state": "truly_absent_or_placeholder",
            "has_valid_age_or_bmi_xml": False,
            "n_xml_attributes": 0,
        }
    return classify_single_sample_element(els[0], ena_disease=ena_disease, ena_sex=ena_sex)


def _http_get_text(url: str, accept: str = "*/*", timeout: int = 25) -> str:
    req = urllib.request.Request(
        url, headers={"User-Agent": USER_AGENT, "Accept": accept}
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def run_stratified_biosample_xml_audit(
    tier1_jsonl: Path = TIER1_JSONL,
    per_cohort: int = 100,
    seed: int = 42,
    out_json: Path = RESULTS_DIR / "tier1_biosample_xml_audit.json",
) -> Dict:
    """Audit native BioSample XML across stratified random sample (4 x 100 = 400)."""
    by_cohort: Dict[str, List[Dict]] = defaultdict(list)
    with tier1_jsonl.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                rec = json.loads(line)
                by_cohort[rec["cohort_group"]].append(rec)

    rng = random.Random(seed)
    sampled: List[Dict] = []
    for cohort in ("human_gut", "human_non_gut", "soil", "aquatic"):
        pool = sorted(by_cohort[cohort], key=lambda r: r["sample_accession"])
        chosen = rng.sample(pool, min(per_cohort, len(pool)))
        sampled.extend(chosen)

    rec_by_acc = {r["sample_accession"]: r for r in sampled}
    all_accs = [r["sample_accession"] for r in sampled]
    results_by_acc: Dict[str, Dict] = {}

    batch_size = 20
    for start in range(0, len(all_accs), batch_size):
        chunk = all_accs[start : start + batch_size]
        url = f"https://www.ebi.ac.uk/ena/browser/api/xml/{','.join(chunk)}"
        xml_text = _http_get_text(url, accept="application/xml", timeout=30)
        for el in extract_sample_elements(xml_text):
            # Match back to primary/secondary accession
            ids_in_el = {el.attrib.get("accession", "")}
            for id_node in el.findall(".//PRIMARY_ID") + el.findall(".//SECONDARY_ID") + el.findall(".//EXT_ID"):
                if id_node.text:
                    ids_in_el.add(id_node.text.strip())
            matched_acc = next((a for a in chunk if a in ids_in_el), None)
            if matched_acc and matched_acc not in results_by_acc:
                r = rec_by_acc[matched_acc]
                ena_dis = r.get("disease") or r.get("host_status") or ""
                ena_sx = r.get("host_sex") or ""
                cls = classify_single_sample_element(el, ena_disease=ena_dis, ena_sex=ena_sx)
                cls["sample_accession"] = matched_acc
                cls["cohort_group"] = r["cohort_group"]
                cls["study_accession"] = r["study_accession"]
                results_by_acc[matched_acc] = cls
        time.sleep(0.15)

    # Fallback single fetch for any missed accession
    for acc in all_accs:
        if acc not in results_by_acc:
            try:
                xml_text = _http_get_text(
                    f"https://www.ebi.ac.uk/ena/browser/api/xml/{acc}",
                    accept="application/xml",
                    timeout=20,
                )
                r = rec_by_acc[acc]
                cls = classify_biosample_xml(
                    xml_text,
                    ena_disease=r.get("disease") or r.get("host_status") or "",
                    ena_sex=r.get("host_sex") or "",
                )
                cls["sample_accession"] = acc
                cls["cohort_group"] = r["cohort_group"]
                cls["study_accession"] = r["study_accession"]
                results_by_acc[acc] = cls
            except Exception as exc:
                r = rec_by_acc[acc]
                results_by_acc[acc] = {
                    "sample_accession": acc,
                    "cohort_group": r["cohort_group"],
                    "study_accession": r["study_accession"],
                    "disease_state": "fetch_error",
                    "matched_disease_source": str(exc),
                    "sex_state": "fetch_error",
                    "has_valid_age_or_bmi_xml": False,
                    "n_xml_attributes": 0,
                }

    rows = [results_by_acc[a] for a in all_accs]

    def summarize_subset(sub: List[Dict]) -> Dict:
        n = max(len(sub), 1)
        d_cnt = Counter(x["disease_state"] for x in sub)
        s_cnt = Counter(x["sex_state"] for x in sub)
        age_bmi = sum(1 for x in sub if x["has_valid_age_or_bmi_xml"])
        sources = Counter(
            x["matched_disease_source"]
            for x in sub
            if x["disease_state"] in ("canonical_mixs_xml", "non_standard_xml_or_title")
        )
        return {
            "n_samples": len(sub),
            "disease_counts": dict(d_cnt),
            "disease_pct": {k: round(100.0 * v / n, 2) for k, v in d_cnt.items()},
            "sex_counts": dict(s_cnt),
            "sex_pct": {k: round(100.0 * v / n, 2) for k, v in s_cnt.items()},
            "valid_age_or_bmi_xml_count": age_bmi,
            "valid_age_or_bmi_xml_pct": round(100.0 * age_bmi / n, 2),
            "top_xml_disease_sources": dict(sources.most_common(12)),
        }

    human_rows = [r for r in rows if r["cohort_group"] in ("human_gut", "human_non_gut")]
    by_c_summary = {
        c: summarize_subset([r for r in rows if r["cohort_group"] == c])
        for c in ("human_gut", "human_non_gut", "soil", "aquatic")
    }
    payload = {
        "seed": seed,
        "total_audited_xml": len(rows),
        "all_cohorts_summary": summarize_subset(rows),
        "human_cohorts_summary": summarize_subset(human_rows),
        "by_cohort": by_c_summary,
        "samples": rows,
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload


def _strip_accents_latex(s: str) -> str:
    for _ in range(3):
        s = re.sub(r"\\[a-zA-Z]+\{([^{}]*)\}", r"\1", s)
    s = re.sub(r"\\['`^\"~=.]{?([a-zA-Z])}?", r"\1", s)
    s = s.replace("{", "").replace("}", "").replace("-", " ")
    s = re.sub(r"\s+", " ", s).strip()
    nfkd = unicodedata.normalize("NFKD", s)
    return "".join(ch for ch in nfkd if not unicodedata.combining(ch)).lower()


def parse_bibtex_entries(bib_text: str) -> List[Dict]:
    entries = []
    for m in re.finditer(r"@(\w+)\{([^,\s]+),(.*?)\n\}", bib_text, flags=re.DOTALL):
        etype, key, body = m.group(1), m.group(2), m.group(3)
        fields = {}
        for fm in re.finditer(
            r"(\w+)\s*=\s*\{((?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*)\}", body
        ):
            fields[fm.group(1).lower()] = re.sub(r"\s+", " ", fm.group(2)).strip()
        first_author = fields.get("author", "").split(" and ")[0].split(",")[0].strip()
        entries.append(
            {
                "entry_type": etype,
                "citekey": key,
                "first_author": first_author,
                "title": fields.get("title", ""),
                "journal": fields.get("journal", ""),
                "year": fields.get("year", ""),
                "doi": fields.get("doi", ""),
            }
        )
    return entries


def verify_bibtex_dois(
    bib_path: Path = BIB_PATH,
    out_json: Path = RESULTS_DIR / "reference_doi_audit.json",
) -> Dict:
    """Verify every BibTeX entry against Crossref, DOI Handle API, and EuropePMC."""
    entries = parse_bibtex_entries(bib_path.read_text(encoding="utf-8"))
    audited = []
    for item in entries:
        doi = item["doi"].strip()
        rec = dict(item)
        rec["verified"] = False
        rec["source_api"] = None
        rec["resolved_title"] = ""
        rec["resolved_year"] = ""
        rec["resolved_first_author"] = ""
        rec["notes"] = []

        if not doi:
            rec["notes"].append("Missing DOI")
            audited.append(rec)
            continue

        # 1. Try Crossref API
        try:
            url = f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='')}"
            raw = json.loads(_http_get_text(url, accept="application/json", timeout=20))
            msg = raw.get("message", {})
            cr_titles = msg.get("title") or []
            cr_title = cr_titles[0] if cr_titles else ""
            authors = msg.get("author") or []
            cr_author = authors[0].get("family", "") if authors else ""
            yr = ""
            for date_key in ("published-print", "published-online", "issued", "created"):
                dp = (msg.get(date_key) or {}).get("date-parts")
                if dp and dp[0]:
                    yr = str(dp[0][0])
                    break
            rec["source_api"] = "crossref"
            rec["resolved_title"] = cr_title
            rec["resolved_year"] = yr
            rec["resolved_first_author"] = cr_author
        except Exception as exc:
            rec["notes"].append(f"Crossref lookup note: {exc}")

        # 2. Fallback to EuropePMC if Crossref did not return title
        if not rec["resolved_title"]:
            try:
                q = urllib.parse.quote(f'DOI:"{doi}"')
                epmc_url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={q}&format=json"
                epmc = json.loads(_http_get_text(epmc_url, accept="application/json", timeout=20))
                res_list = (epmc.get("resultList") or {}).get("result") or []
                if res_list:
                    hit = res_list[0]
                    rec["source_api"] = "europepmc"
                    rec["resolved_title"] = hit.get("title", "")
                    rec["resolved_year"] = str(hit.get("pubYear", ""))
                    rec["resolved_first_author"] = (hit.get("authorString", "").split(",")[0]).strip()
            except Exception as exc:
                rec["notes"].append(f"EuropePMC note: {exc}")

        # 3. Fallback to official DOI handle server check
        if not rec["resolved_title"]:
            try:
                h_url = f"https://doi.org/api/handles/{urllib.parse.quote(doi, safe='/')}"
                h_data = json.loads(_http_get_text(h_url, accept="application/json", timeout=20))
                if h_data.get("responseCode") == 1:
                    rec["source_api"] = "doi_handle"
                    rec["notes"].append("Handle resolves (responseCode=1)")
            except Exception as exc:
                rec["notes"].append(f"Handle check note: {exc}")

        # Validate author & title lexical similarity
        bib_auth_norm = _strip_accents_latex(item["first_author"])
        res_auth_norm = _strip_accents_latex(rec["resolved_first_author"])
        bib_words = set(re.findall(r"[a-z0-9]{4,}", _strip_accents_latex(item["title"])))
        res_words = set(re.findall(r"[a-z0-9]{4,}", _strip_accents_latex(rec["resolved_title"])))
        overlap = (
            len(bib_words & res_words) / float(max(min(len(bib_words), len(res_words)), 1))
            if bib_words and res_words
            else 0.0
        )
        rec["title_token_overlap"] = round(overlap, 3)
        auth_ok = bool(
            bib_auth_norm
            and res_auth_norm
            and (bib_auth_norm in res_auth_norm or res_auth_norm in bib_auth_norm)
        )
        rec["author_match"] = auth_ok
        if rec["resolved_title"] and overlap >= 0.6 and auth_ok:
            rec["verified"] = True
        else:
            rec["notes"].append(
                f"Check mismatch: bib_auth={item['first_author']} vs api_auth={rec['resolved_first_author']}; overlap={overlap:.2f}"
            )

        audited.append(rec)
        time.sleep(0.08)

    summary = {
        "total_entries": len(audited),
        "verified_count": sum(1 for a in audited if a["verified"]),
        "unverified_keys": [a["citekey"] for a in audited if not a["verified"]],
        "entries": audited,
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-xml", action="store_true")
    parser.add_argument("--skip-doi", action="store_true")
    parser.add_argument("--per-cohort", type=int, default=100)
    args = parser.parse_args()

    if not args.skip_doi:
        doi_res = verify_bibtex_dois()
        print(
            f"[DOI AUDIT] Verified {doi_res['verified_count']} / {doi_res['total_entries']} BibTeX entries. "
            f"Unverified: {doi_res['unverified_keys']}"
        )
    if not args.skip_xml:
        xml_res = run_stratified_biosample_xml_audit(per_cohort=args.per_cohort)
        print(
            f"[XML AUDIT] Audited {xml_res['total_audited_xml']} BioSample XMLs. "
            f"All cohorts disease states: {xml_res['all_cohorts_summary']['disease_pct']} | "
            f"Human cohorts (n=200): {xml_res['human_cohorts_summary']['disease_pct']}"
        )


if __name__ == "__main__":
    main()
