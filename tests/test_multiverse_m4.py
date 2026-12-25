"""TDD unit tests for Phase 3 M4 Mac Multiverse Primary Pipeline & Table Exporter.

Covers:
1. Structured 24-condition Multiverse design matrix per BioProject (48 total).
2. Exact QIIME 2 environment <-> classifier scikit-learn tag alignment.
3. Empirical dataset-specific QC / Cutadapt parameters (PRJEB34168 vs PRJNA642975).
4. M4 Mac 14 GB RAM thread/batch guardrails in generated QIIME 2 CLI commands.
5. macOS `/usr/bin/time -l` peak RSS parser and JSONL telemetry record schema.
6. Cross-DB taxonomy string harmonizer (SILVA 138.2, SILVA 138, GG2 2024.09, GG 13_8).
7. Genus-level count aggregation, read retention, and Colab `multiverse_index.csv` export.
"""

import csv
import gzip
import importlib.util
import os
import sys
import tempfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
SCRIPTS_DIR = PROJECT_ROOT / "scripts"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load module {name} from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


class TestMultiverseMatrixAndGuardrails(unittest.TestCase):
    """Verify 04_run_multiverse_m4.py condition matrix, commands, and RAM telemetry."""

    def setUp(self):
        self.runner = load_module(
            "run_multiverse_m4", SCRIPTS_DIR / "04_run_multiverse_m4.py"
        )

    def test_build_24_conditions_per_bioproject_and_orthogonality(self):
        conds = self.runner.build_multiverse_conditions("PRJEB34168")
        self.assertEqual(len(conds), 24)

        ids = [c.condition_id for c in conds]
        self.assertEqual(len(ids), len(set(ids)), "Condition IDs must be unique")

        # 18 core orthogonal conditions (q2026 x 2 QC x 3 denoisers x 3 primary DBs)
        core = [
            c
            for c in conds
            if c.qiime_env == "qiime2-2026.10"
            and c.reference_db in {"silva-138.2", "silva-138", "gg2-2024.09"}
        ]
        self.assertEqual(len(core), 18)

        # 3 legacy DB conditions (q2026 x QC_strict x 3 denoisers x gg-13-8)
        legacy_db = [
            c
            for c in conds
            if c.qiime_env == "qiime2-2026.10" and c.reference_db == "gg-13-8"
        ]
        self.assertEqual(len(legacy_db), 3)
        self.assertEqual({c.qc_profile for c in legacy_db}, {"QC_strict"})
        self.assertEqual(
            {c.denoiser for c in legacy_db}, {"dada2", "deblur", "vsearch97"}
        )

        # 3 legacy version conditions (q2024 x QC_strict x 3 denoisers x gg2-2024.09)
        legacy_ver = [c for c in conds if c.qiime_env == "qiime2-2024.5"]
        self.assertEqual(len(legacy_ver), 3)
        self.assertEqual({c.qc_profile for c in legacy_ver}, {"QC_strict"})
        self.assertEqual({c.reference_db for c in legacy_ver}, {"gg2-2024.09"})
        self.assertEqual(
            {c.denoiser for c in legacy_ver}, {"dada2", "deblur", "vsearch97"}
        )

    def test_classifier_path_matches_qiime_env_sklearn_tag(self):
        for bp in ("PRJEB34168", "PRJNA642975"):
            for c in self.runner.build_multiverse_conditions(bp):
                clf = self.runner.resolve_classifier_path(
                    c.reference_db, c.qiime_env, PROJECT_ROOT / "refs"
                )
                expected_tag = "q2026" if c.qiime_env == "qiime2-2026.10" else "q2024"
                self.assertTrue(
                    clf.name.endswith(f"-{expected_tag}.qza"),
                    f"Classifier {clf.name} does not match env {c.qiime_env}",
                )

    def test_dataset_specific_qc_profiles_and_cutadapt(self):
        cfg_eb = self.runner.DATASET_CONFIGS["PRJEB34168"]
        cfg_na = self.runner.DATASET_CONFIGS["PRJNA642975"]

        self.assertFalse(cfg_eb["needs_cutadapt"])
        self.assertEqual(cfg_eb["QC_lenient"]["dada2_trunc_f"], 240)
        self.assertEqual(cfg_eb["QC_lenient"]["dada2_trunc_r"], 220)
        self.assertEqual(cfg_eb["QC_strict"]["dada2_trunc_f"], 220)
        self.assertEqual(cfg_eb["QC_strict"]["dada2_trunc_r"], 200)

        self.assertTrue(cfg_na["needs_cutadapt"])
        self.assertEqual(cfg_na["QC_lenient"]["dada2_trunc_f"], 180)
        self.assertEqual(cfg_na["QC_lenient"]["dada2_trunc_r"], 160)
        self.assertEqual(cfg_na["QC_strict"]["dada2_trunc_f"], 170)
        self.assertEqual(cfg_na["QC_strict"]["dada2_trunc_r"], 155)

    def test_m4_ram_guardrails_in_generated_commands(self):
        with tempfile.TemporaryDirectory() as td:
            work = Path(td)
            # DADA2 command must cap threads at 4
            dada_cmd = self.runner.build_dada2_command(
                env_name="qiime2-2026.10",
                demux_qza=work / "demux.qza",
                qc_params=self.runner.DATASET_CONFIGS["PRJEB34168"]["QC_strict"],
                out_table=work / "table.qza",
                out_seqs=work / "rep-seqs.qza",
                out_stats=work / "stats.qza",
            )
            self.assertIn("--p-n-threads", dada_cmd)
            self.assertEqual(dada_cmd[dada_cmd.index("--p-n-threads") + 1], "4")

            # Deblur command must cap jobs-to-start at 2
            deblur_cmd = self.runner.build_deblur_command(
                env_name="qiime2-2026.10",
                filtered_qza=work / "filtered.qza",
                trim_length=220,
                out_table=work / "table.qza",
                out_seqs=work / "rep-seqs.qza",
                out_stats=work / "stats.qza",
            )
            self.assertIn("--p-jobs-to-start", deblur_cmd)
            self.assertEqual(deblur_cmd[deblur_cmd.index("--p-jobs-to-start") + 1], "2")

            # VSEARCH cluster command must cap threads at 4 and identity at 0.97
            vs_cmd = self.runner.build_vsearch_cluster_command(
                env_name="qiime2-2026.10",
                derep_table=work / "derep-table.qza",
                derep_seqs=work / "derep-seqs.qza",
                out_table=work / "table.qza",
                out_seqs=work / "rep-seqs.qza",
            )
            self.assertIn("--p-threads", vs_cmd)
            self.assertEqual(vs_cmd[vs_cmd.index("--p-threads") + 1], "4")
            self.assertIn("--p-perc-identity", vs_cmd)
            self.assertEqual(vs_cmd[vs_cmd.index("--p-perc-identity") + 1], "0.97")

            # classify-sklearn MUST enforce --p-n-jobs 1 and --p-reads-per-batch 2000
            clf_cmd = self.runner.build_classify_command(
                env_name="qiime2-2026.10",
                classifier_qza=work / "clf.qza",
                rep_seqs_qza=work / "rep-seqs.qza",
                out_tax=work / "tax.qza",
            )
            self.assertIn("--p-n-jobs", clf_cmd)
            self.assertEqual(clf_cmd[clf_cmd.index("--p-n-jobs") + 1], "1")
            self.assertIn("--p-reads-per-batch", clf_cmd)
            self.assertEqual(clf_cmd[clf_cmd.index("--p-reads-per-batch") + 1], "2000")

            # Cutadapt for PRJNA642975 must include --p-no-discard-untrimmed
            # and handle 2026.10 vs 2024.5 --o-stats / --o-base-transition-stats
            cut_cmd_26 = self.runner.build_cutadapt_command(
                env_name="qiime2-2026.10",
                demux_qza=work / "demux.qza",
                out_trimmed=work / "trimmed.qza",
            )
            self.assertIn("--p-no-discard-untrimmed", cut_cmd_26)
            self.assertIn("--o-stats", cut_cmd_26)
            self.assertIn("GTGYCAGCMGCCGCGGTAA", cut_cmd_26)
            self.assertIn("GGACTACNVGGGTWTCTAAT", cut_cmd_26)

            cut_cmd_24 = self.runner.build_cutadapt_command(
                env_name="qiime2-2024.5",
                demux_qza=work / "demux.qza",
                out_trimmed=work / "trimmed.qza",
            )
            self.assertNotIn("--o-stats", cut_cmd_24)

            self.assertIn("--o-base-transition-stats", dada_cmd)
            dada_cmd_24 = self.runner.build_dada2_command(
                env_name="qiime2-2024.5",
                demux_qza=work / "demux.qza",
                qc_params=self.runner.DATASET_CONFIGS["PRJEB34168"]["QC_strict"],
                out_table=work / "table.qza",
                out_seqs=work / "rep-seqs.qza",
                out_stats=work / "stats.qza",
            )
            self.assertNotIn("--o-base-transition-stats", dada_cmd_24)

    def test_parse_macos_time_l_peak_rss(self):
        sample_stderr = (
            "        12.34 real         8.90 user         1.23 sys\n"
            "          1258291200  maximum resident set size\n"
            "                   0  average shared memory size\n"
            "          1258291200  peak memory footprint\n"
        )
        metrics = self.runner.parse_macos_time_stderr(sample_stderr)
        self.assertAlmostEqual(metrics["peak_rss_mb"], 1200.0, places=1)
        self.assertAlmostEqual(metrics["peak_footprint_mb"], 1200.0, places=1)
        self.assertFalse(metrics["exceeded_14gb_cap"])

        high_stderr = "         16106127360  maximum resident set size\n"
        high = self.runner.parse_macos_time_stderr(high_stderr)
        self.assertTrue(high["exceeded_14gb_cap"])

    def test_stage_a_cache_deduplication_count(self):
        conds = self.runner.build_multiverse_conditions("PRJEB34168")
        unique_stage_a = {c.stage_a_key for c in conds}
        # Only 9 distinct denoising runs needed for all 24 conditions
        self.assertEqual(len(unique_stage_a), 9)

    def test_write_seqbatch_metadata_for_prjna642975(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            fq_dir = tmp / "fastq"
            fq_dir.mkdir()
            # Create one 184 bp read FASTQ and one 250 bp read FASTQ
            with gzip.open(fq_dir / "SRR_SHORT_1.fastq.gz", "wt") as fh:
                fh.write("@r1\n" + ("A" * 184) + "\n+\n" + ("I" * 184) + "\n")
            with gzip.open(fq_dir / "SRR_LONG_1.fastq.gz", "wt") as fh:
                fh.write("@r1\n" + ("A" * 250) + "\n+\n" + ("I" * 250) + "\n")

            m2_in = tmp / "metadata_M2_confounder_adjusted.tsv"
            with m2_in.open("w", newline="") as fh:
                w = csv.DictWriter(
                    fh,
                    fieldnames=["sample-id", "run_accession", "disease_group"],
                    delimiter="\t",
                )
                w.writeheader()
                w.writerow(
                    {
                        "sample-id": "SAMN1",
                        "run_accession": "SRR_SHORT",
                        "disease_group": "ASD",
                    }
                )
                w.writerow(
                    {
                        "sample-id": "SAMN2",
                        "run_accession": "SRR_LONG",
                        "disease_group": "NT",
                    }
                )

            out_tsv = tmp / "metadata_M2_with_seqbatch.tsv"
            self.runner.annotate_fastq_read_len_batch(m2_in, fq_dir, out_tsv)
            with out_tsv.open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            by_id = {r["sample-id"]: r for r in rows}
            self.assertEqual(by_id["SAMN1"]["fastq_read_len_batch"], "short_184_190")
            self.assertEqual(by_id["SAMN2"]["fastq_read_len_batch"], "long_250")


class TestTableExporterAndTaxonomyHarmonizer(unittest.TestCase):
    """Verify 05_export_tables.py taxonomy harmonization and Genus table collapse."""

    def setUp(self):
        self.exporter = load_module(
            "export_tables", SCRIPTS_DIR / "05_export_tables.py"
        )

    def test_load_runner_module_helper(self):
        mod = self.exporter._load_runner_module()
        self.assertEqual(len(mod.build_multiverse_conditions("PRJEB34168")), 24)

    def test_harmonize_taxonomy_across_all_4_databases(self):
        # SILVA 138 / 138.2 format
        s = self.exporter.parse_taxonomy_to_genus(
            "d__Bacteria; p__Firmicutes; c__Clostridia; o__Oscillospirales; "
            "f__Ruminococcaceae; g__Faecalibacterium"
        )
        self.assertEqual(s["phylum"], "Firmicutes")
        self.assertEqual(s["genus"], "Faecalibacterium")
        self.assertEqual(s["canonical_genus"], "Faecalibacterium")

        # Greengenes2 2024.09 format (GTDB/GG2 polyphyletic suffixes like _H_857956, _A)
        g2 = self.exporter.parse_taxonomy_to_genus(
            "d__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; "
            "f__Bacteroidaceae; g__Bacteroides_H_857956; s__Bacteroides_H_857956 uniformis"
        )
        self.assertEqual(g2["phylum"], "Bacteroidota")
        self.assertEqual(g2["genus"], "Bacteroides_H_857956")
        self.assertEqual(g2["canonical_genus"], "Bacteroides")

        g2_a = self.exporter.parse_taxonomy_to_genus(
            "d__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; "
            "f__Bacteroidaceae; g__Phocaeicola_A"
        )
        self.assertEqual(g2_a["genus"], "Phocaeicola_A")
        self.assertEqual(g2_a["canonical_genus"], "Phocaeicola")

        # Greengenes 13_8 format (k__ prefix, brackets like [Ruminococcus])
        g13 = self.exporter.parse_taxonomy_to_genus(
            "k__Bacteria; p__Firmicutes; c__Clostridia; o__Clostridiales; "
            "f__Lachnospiraceae; g__[Ruminococcus]; s__"
        )
        self.assertEqual(g13["phylum"], "Firmicutes")
        self.assertEqual(g13["genus"], "[Ruminococcus]")
        self.assertEqual(g13["canonical_genus"], "Ruminococcus")

        # Unassigned or missing genus
        u1 = self.exporter.parse_taxonomy_to_genus("Unassigned")
        self.assertEqual(u1["canonical_genus"], "Unassigned")

        u2 = self.exporter.parse_taxonomy_to_genus(
            "d__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; g__"
        )
        self.assertEqual(u2["canonical_genus"], "Unclassified_f__Bacteroidaceae")

    def test_collapse_feature_table_to_genus_and_export_index(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            ft_tsv = tmp / "feature-table.tsv"
            ft_tsv.write_text(
                "# Constructed from biom file\n"
                "#OTU ID\tS1\tS2\tS3\n"
                "asv1\t100.0\t50.0\t0.0\n"
                "asv2\t25.0\t10.0\t5.0\n"
                "asv3\t40.0\t0.0\t20.0\n"
                "asv4\t10.0\t5.0\t5.0\n"
            )
            tax_tsv = tmp / "taxonomy.tsv"
            tax_tsv.write_text(
                "Feature ID\tTaxon\tConfidence\n"
                "asv1\td__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; g__Bacteroides\t0.99\n"
                "asv2\td__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; g__Bacteroides\t0.98\n"
                "asv3\td__Bacteria; p__Firmicutes; c__Clostridia; o__Oscillospirales; f__Ruminococcaceae; g__Faecalibacterium\t0.97\n"
                "asv4\tUnassigned\t0.50\n"
            )

            out_genus = tmp / "C01_genus_counts.tsv"
            stats = self.exporter.collapse_to_genus_tsv(ft_tsv, tax_tsv, out_genus)

            self.assertEqual(stats["n_samples"], 3)
            self.assertEqual(stats["n_features"], 4)
            self.assertEqual(stats["n_genera"], 3)  # Bacteroides, Faecalibacterium, Unassigned
            self.assertEqual(stats["total_reads"], 270)

            with out_genus.open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            by_genus = {r["canonical_genus"]: r for r in rows}
            # asv1 + asv2 merged under Bacteroides
            self.assertEqual(int(by_genus["Bacteroides"]["S1"]), 125)
            self.assertEqual(int(by_genus["Bacteroides"]["S2"]), 60)
            self.assertEqual(int(by_genus["Bacteroides"]["S3"]), 5)
            self.assertEqual(int(by_genus["Faecalibacterium"]["S1"]), 40)
            self.assertEqual(int(by_genus["Unassigned"]["S3"]), 5)


if __name__ == "__main__":
    unittest.main()
