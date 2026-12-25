"""TDD unit and integration tests for Phase 2 pipeline scripts.

Validates:
1. scripts/01_fetch_tier1_metadata.py (ENA parsing, BioSample deduplication, file export)
2. scripts/02_audit_metadata.py (MIxS-12 compliance, lexical entropy, geo/temporal consistency,
   Tier 2 M0/M1/M2 metadata transformations for PRJEB34168 & PRJNA642975, QIIME 2 manifests)
3. scripts/03_fetch_tier2_fastq.sh & envs/ setup scripts syntax and structure
"""

import importlib.util
import json
import math
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

WORKSPACE_DIR = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
SCRIPTS_DIR = WORKSPACE_DIR / "scripts"
ENVS_DIR = WORKSPACE_DIR / "envs"


def load_module(module_name: str, file_path: Path):
    """Dynamically load a Python script whose filename starts with digits."""
    if not file_path.is_file():
        raise FileNotFoundError(f"Expected script not found: {file_path}")
    spec = importlib.util.spec_from_file_location(module_name, str(file_path))
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


class TestTier1MetadataFetcher(unittest.TestCase):
    """Tests for scripts/01_fetch_tier1_metadata.py."""

    def setUp(self):
        self.mod = load_module("fetch_tier1", SCRIPTS_DIR / "01_fetch_tier1_metadata.py")

    def test_normalize_and_deduplicate_by_biosample(self):
        raw_rows = [
            {
                "sample_accession": "SAMN0001",
                "study_accession": "PRJNA111",
                "run_accession": "SRR0001",
                "scientific_name": "human gut metagenome",
                "collection_date": "2022-05-10",
                "first_public": "2023-01-15",
                "country": "USA",
                "lat": "41.31",
                "lon": "-72.93",
                "host": "Homo sapiens",
                "host_sex": "female",
                "host_body_site": "feces",
                "host_status": "healthy",
                "disease": "",
                "environment_biome": "human gut",
                "environment_feature": "colon",
                "environment_material": "stool",
                "instrument_platform": "ILLUMINA",
                "library_layout": "PAIRED",
                "read_count": "50000",
                "fastq_bytes": "12000000;12500000",
            },
            # Duplicate BioSample with fewer metadata fields and lower read_count
            {
                "sample_accession": "SAMN0001",
                "study_accession": "PRJNA111",
                "run_accession": "SRR0002",
                "scientific_name": "human gut metagenome",
                "collection_date": "",
                "first_public": "2023-01-15",
                "country": "USA",
                "lat": "",
                "lon": "",
                "host": "",
                "host_sex": "",
                "host_body_site": "",
                "host_status": "",
                "disease": "",
                "environment_biome": "",
                "environment_feature": "",
                "environment_material": "",
                "instrument_platform": "ILLUMINA",
                "library_layout": "PAIRED",
                "read_count": "10000",
                "fastq_bytes": "5000000",
            },
            {
                "sample_accession": "SAMN0002",
                "study_accession": "PRJNA222",
                "run_accession": "SRR0003",
                "scientific_name": "soil metagenome",
                "collection_date": "missing",
                "first_public": "2024-02-01",
                "country": "Germany",
                "lat": "52.52",
                "lon": "13.40",
                "host": "not applicable",
                "host_sex": "",
                "host_body_site": "",
                "host_status": "",
                "disease": "",
                "environment_biome": "terrestrial biome",
                "environment_feature": "soil",
                "environment_material": "soil",
                "instrument_platform": "ILLUMINA",
                "library_layout": "PAIRED",
                "read_count": "42000",
                "fastq_bytes": "8000000;8200000",
            },
        ]
        norm = [self.mod.normalize_ena_record(r, "human_gut") for r in raw_rows[:2]] + [
            self.mod.normalize_ena_record(raw_rows[2], "environmental")
        ]
        dedup = self.mod.deduplicate_by_biosample(norm)
        self.assertEqual(len(dedup), 2)
        by_id = {r["sample_accession"]: r for r in dedup}
        self.assertEqual(by_id["SAMN0001"]["run_accession"], "SRR0001")
        self.assertEqual(by_id["SAMN0001"]["read_count"], 50000)
        self.assertEqual(by_id["SAMN0002"]["cohort_group"], "environmental")

    def test_write_tier1_outputs(self):
        records = [
            self.mod.normalize_ena_record(
                {
                    "sample_accession": "SAMN0001",
                    "study_accession": "PRJNA111",
                    "run_accession": "SRR0001",
                    "scientific_name": "human gut metagenome",
                    "collection_date": "2022-05-10",
                    "first_public": "2023-01-15",
                    "country": "USA",
                    "lat": "41.31",
                    "lon": "-72.93",
                    "host": "Homo sapiens",
                    "read_count": "50000",
                    "fastq_bytes": "1000;1000",
                },
                "human_gut",
            )
        ]
        with tempfile.TemporaryDirectory() as tmp:
            jsonl_path, tsv_path = self.mod.write_tier1_outputs(records, Path(tmp))
            self.assertTrue(jsonl_path.is_file())
            self.assertTrue(tsv_path.is_file())
            lines = jsonl_path.read_text(encoding="utf-8").strip().splitlines()
            self.assertEqual(len(lines), 1)
            self.assertEqual(json.loads(lines[0])["sample_accession"], "SAMN0001")
            tsv_lines = tsv_path.read_text(encoding="utf-8").strip().splitlines()
            self.assertEqual(len(tsv_lines), 2)


class TestMetadataAuditorAndTier2Builder(unittest.TestCase):
    """Tests for scripts/02_audit_metadata.py."""

    def setUp(self):
        self.mod = load_module("audit_metadata", SCRIPTS_DIR / "02_audit_metadata.py")

    def test_pseudo_missing_detection(self):
        for bad in (
            "",
            None,
            "NA",
            "n/a",
            "missing",
            "Missing: not collected",
            "not applicable",
            "Not Provided",
            "unknown",
            "restricted access",
            "-",
        ):
            self.assertTrue(self.mod.is_pseudo_missing(bad), f"Expected pseudo-missing for {bad!r}")

        for good in ("Homo sapiens", "USA", "2021-05-12", "female", "0", "25.4"):
            self.assertFalse(self.mod.is_pseudo_missing(good), f"Unexpected pseudo-missing for {good!r}")

    def test_shannon_entropy(self):
        self.assertAlmostEqual(self.mod.compute_shannon_entropy(["male", "male", "male"]), 0.0, places=5)
        self.assertAlmostEqual(
            self.mod.compute_shannon_entropy(["male", "female", "male", "female"]), 1.0, places=5
        )
        self.assertAlmostEqual(
            self.mod.compute_shannon_entropy(["a", "b", "c", "d"]), 2.0, places=5
        )
        self.assertEqual(self.mod.compute_shannon_entropy([]), 0.0)

    def test_geo_consistency_checks(self):
        # Consistent USA (Yale)
        self.assertEqual(self.mod.check_geo_consistency("USA: New Haven", 41.31, -72.93), "consistent")
        # Consistent China (Kunming)
        self.assertEqual(self.mod.check_geo_consistency("China", 25.05, 102.68), "consistent")
        # Inconsistent: China coords labeled as USA
        self.assertEqual(self.mod.check_geo_consistency("USA", 25.05, 102.68), "inconsistent")
        # Inconsistent: Null island (0, 0) labeled as Germany
        self.assertEqual(self.mod.check_geo_consistency("Germany", 0.0, 0.0), "inconsistent")
        # Out-of-bounds latitude
        self.assertEqual(self.mod.check_geo_consistency("USA", 95.0, -72.0), "inconsistent")
        # Missing coordinates
        self.assertEqual(self.mod.check_geo_consistency("USA", "", ""), "missing_coords")

    def test_temporal_consistency_checks(self):
        self.assertEqual(self.mod.check_temporal_consistency("2020-05-01", "2021-06-15"), "valid")
        self.assertEqual(self.mod.check_temporal_consistency("2019-01-01/2020-12-31", "2022-03-01"), "valid")
        # Collection date AFTER public release date -> inverted
        self.assertEqual(self.mod.check_temporal_consistency("2024-08-10", "2022-01-01"), "inverted")
        # Implausible ancient date
        self.assertEqual(self.mod.check_temporal_consistency("1900-01-01", "2022-01-01"), "implausible")
        # Missing / placeholder
        self.assertEqual(self.mod.check_temporal_consistency("missing", "2022-01-01"), "missing")

    def test_audit_tier1_records_summary(self):
        records = [
            {
                "sample_accession": "S1",
                "study_accession": "P1",
                "cohort_group": "human_gut",
                "collection_date": "2021-03-15",
                "first_public": "2022-01-01",
                "country": "USA",
                "lat": "41.31",
                "lon": "-72.93",
                "environment_biome": "human gut",
                "environment_feature": "colon",
                "environment_material": "stool",
                "host": "Homo sapiens",
                "host_sex": "female",
                "host_body_site": "feces",
                "host_status": "healthy",
                "disease": "healthy",
                "instrument_platform": "ILLUMINA",
                "library_strategy": "AMPLICON",
            },
            {
                "sample_accession": "S2",
                "study_accession": "P2",
                "cohort_group": "human_gut",
                "collection_date": "2025-01-01",
                "first_public": "2022-01-01",
                "country": "USA",
                "lat": "31.20",
                "lon": "121.40",
                "environment_biome": "not applicable",
                "environment_feature": "missing",
                "environment_material": "not collected",
                "host": "Homo sapiens",
                "host_sex": "Female",
                "host_body_site": "stool",
                "host_status": "",
                "disease": "not applicable",
                "instrument_platform": "ILLUMINA",
                "library_strategy": "AMPLICON",
            },
        ]
        summary = self.mod.audit_tier1_records(records)
        self.assertEqual(summary["total_samples"], 2)
        self.assertEqual(summary["total_bioprojects"], 2)
        self.assertIn("mixs_12_compliance", summary)
        self.assertIn("lexical_entropy", summary)
        self.assertEqual(summary["geo_consistency"]["counts"]["consistent"], 1)
        self.assertEqual(summary["geo_consistency"]["counts"]["inconsistent"], 1)
        self.assertEqual(summary["temporal_consistency"]["counts"]["valid"], 1)
        self.assertEqual(summary["temporal_consistency"]["counts"]["inverted"], 1)
        self.assertGreater(summary["lexical_entropy"]["host_sex"]["shannon_entropy"], 0.0)

    def test_tier2_m0_m1_m2_transformations_prjeb34168_and_prjna642975(self):
        # Synthetic samples mirroring real PRJEB34168 defects (non-standard names + missing BMI)
        eb_biosamples = [
            {
                "sample_accession": "SAMEA1",
                "run_accession": "ERR1",
                "title": "Healthy01",
                "attributes": {
                    "Submitter Id": "Healthy01",
                    "age": "35",
                    "sex": "female",
                    "body_mass_index": "22.4",
                    "collection_date": "2014-03-27",
                    "geo_loc_name": "USA",
                    "geographic location (latitude)": "41.310726",
                    "geographic location (longitude)": "-72.929916",
                },
            },
            {
                "sample_accession": "SAMEA2",
                "run_accession": "ERR2",
                "title": "MS04",
                "attributes": {
                    "Submitter Id": "MS04",
                    "age": "48",
                    "sex": "male",
                    "collection_date": "2015-08-19",
                    "geo_loc_name": "USA",
                    "geographic location (latitude)": "41.310726",
                    "geographic location (longitude)": "-72.929916",
                },
            },
        ]
        eb_out = self.mod.build_tier2_conditions("PRJEB34168", eb_biosamples)
        self.assertEqual(len(eb_out["M0_raw"]), 2)
        self.assertEqual(eb_out["M0_raw"][0]["raw_host_disease"], "")
        self.assertEqual(eb_out["M1_normalized"][0]["disease_group"], "Healthy")
        self.assertEqual(eb_out["M1_normalized"][1]["disease_group"], "MS")
        self.assertEqual(eb_out["M1_normalized"][1]["host_bmi"], "NA")
        self.assertTrue(eb_out["M2_confounder_adjusted"][0]["complete_case_all_confounders"])
        self.assertFalse(eb_out["M2_confounder_adjusted"][1]["complete_case_all_confounders"])
        self.assertAlmostEqual(float(eb_out["M2_confounder_adjusted"][1]["host_bmi_imputed"]), 22.4)

        # Synthetic samples mirroring real PRJNA642975 defects (ASD/NT in host_genotype + EnvO misuse)
        na_biosamples = [
            {
                "sample_accession": "SAMN1",
                "run_accession": "SRR1",
                "title": "A01",
                "attributes": {
                    "host_genotype": "ASD",
                    "host_age": "5",
                    "host_sex": "male",
                    "collection_date": "2019-04-10",
                    "geo_loc_name": "China",
                    "env_broad_scale": "Asia",
                    "env_local_scale": "biological sample",
                    "cultivar": "missing",
                },
            },
            {
                "sample_accession": "SAMN2",
                "run_accession": "SRR2",
                "title": "N01",
                "attributes": {
                    "host_genotype": "NT",
                    "host_age": "7",
                    "host_sex": "female",
                    "collection_date": "2018-11-02",
                    "geo_loc_name": "China",
                    "env_broad_scale": "Asia",
                    "env_local_scale": "biological sample",
                    "cultivar": "missing",
                },
            },
        ]
        na_out = self.mod.build_tier2_conditions("PRJNA642975", na_biosamples)
        self.assertEqual(na_out["M0_raw"][0]["raw_host_disease"], "")
        self.assertEqual(na_out["M1_normalized"][0]["disease_group"], "ASD")
        self.assertEqual(na_out["M1_normalized"][1]["disease_group"], "NT")
        self.assertTrue(na_out["M1_normalized"][0]["envo_semantic_violation"])
        self.assertEqual(na_out["M2_confounder_adjusted"][0]["collection_batch"], "2019-04")
        self.assertEqual(na_out["M2_confounder_adjusted"][1]["collection_batch"], "2018-11")

    def test_manifest_and_ena_url_parser(self):
        row = {
            "run_accession": "SRR123",
            "sample_accession": "SAMN123",
            "fastq_ftp": "ftp.sra.ebi.ac.uk/vol1/fastq/SRR123/SRR123_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR123/SRR123_2.fastq.gz",
            "fastq_md5": "aaa111;bbb222",
        }
        parsed = self.mod.parse_ena_paired_urls(row)
        self.assertEqual(
            parsed["r1_url"],
            "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR123/SRR123_1.fastq.gz",
        )
        self.assertEqual(
            parsed["r2_url"],
            "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR123/SRR123_2.fastq.gz",
        )
        self.assertEqual(parsed["r1_md5"], "aaa111")
        self.assertEqual(parsed["r2_md5"], "bbb222")

        with tempfile.TemporaryDirectory() as tmp:
            mpath = Path(tmp) / "manifest.tsv"
            self.mod.write_qiime2_manifest(
                [
                    {
                        "sample_id": "SAMN123",
                        "r1_path": "/abs/SRR123_1.fastq.gz",
                        "r2_path": "/abs/SRR123_2.fastq.gz",
                    }
                ],
                mpath,
            )
            lines = mpath.read_text(encoding="utf-8").strip().splitlines()
            self.assertEqual(
                lines[0], "sample-id\tforward-absolute-filepath\treverse-absolute-filepath"
            )
            self.assertEqual(lines[1], "SAMN123\t/abs/SRR123_1.fastq.gz\t/abs/SRR123_2.fastq.gz")


class TestShellScriptsAndEnvSpecs(unittest.TestCase):
    """Validate shell scripts pass bash -n syntax checks and YAML specs exist."""

    def test_env_and_fetch_scripts_exist_and_parse(self):
        for sh in (
            SCRIPTS_DIR / "03_fetch_tier2_fastq.sh",
            ENVS_DIR / "setup_qiime2_m4.sh",
            ENVS_DIR / "fetch_v4_classifiers.sh",
        ):
            self.assertTrue(sh.is_file(), f"Missing script {sh}")
            proc = subprocess.run(["bash", "-n", str(sh)], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, f"bash -n failed for {sh}: {proc.stderr}")

        audit_yml = ENVS_DIR / "metadata-audit.yml"
        self.assertTrue(audit_yml.is_file(), f"Missing {audit_yml}")
        yml_text = audit_yml.read_text(encoding="utf-8")
        for pkg in ("polars", "pandas", "requests", "biopython", "pytest"):
            self.assertIn(pkg, yml_text, f"Expected '{pkg}' in {audit_yml}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
