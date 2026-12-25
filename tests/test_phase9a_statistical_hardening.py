"""TDD unit & QA tests for Phase 9A: Statistical Hardening (Pre-TeX Gate).

Verifies all Critical (S) and Moderate (A/B) adversarial statistical fixes:
1. Categorical `factor()` enforcement for `collection_year` / `*_year` / `*_batch` in `06b_daa_methods.R`.
2. Full-rank (`6/6`) `PRJNA642975 M2_adjusted` including BOTH `fastq_read_len_batch` and `collection_year`.
3. Disentangled year-matched (`PRJNA642975_ASD_2019_batch`, n=16), read-length-matched
   (`PRJNA642975_ASD_short_year`, n=37), and year-adjusted (`PRJNA642975_ASD_batch_year_adj`, n=45)
   sensitivity sub-cohorts.
4. Comprehensive PERMDISP (`betadisper`) table across all 48 primary pipelines and sensitivity sub-cohorts.
5. Descriptive orthogonal sum-of-squares decomposition on native `lfc` (no `z_lfc` denominator leak)
   and `neg_log10_p`, extracting ALL 15 two-way pairs, nonparametric rank-transformed eta^2,
   df-adjusted omega^2, mean + median (IQR), within-DB survivorship sensitivity, and all 3 strictly
   balanced orthogonal blocks (Core 6-axis, 4-DB incl. GG 13_8, QIIME 2 Version Isolation) replacing
   singular 2-level REML fits.
6. Taxon-level NA dropout audit (`taxon_dropout_audit.csv`) and Tier 1 BioProject-clustered
   sensitivity (`tier1_cluster_sensitivity.json`).
7. Faithful reflection in `manuscript/unified_manuscript.md` & journal markdown variants.
"""

import csv
import importlib.util
import json
import os
import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
SCRIPTS_DIR = PROJECT_ROOT / "scripts"
RESULTS_DIR = PROJECT_ROOT / "results"
DAA_DIR = RESULTS_DIR / "multiverse_daa"
SENS_DIR = RESULTS_DIR / "sensitivity_experiments"
MANUSCRIPT_DIR = PROJECT_ROOT / "manuscript"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load module {name} from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


class TestPhase9AStatisticalHardening(unittest.TestCase):
    """Enforce Phase 9A statistical rigor across scripts, outputs, and master manuscript."""

    def test_01_r_engine_forces_categorical_collection_year(self):
        r_code = (SCRIPTS_DIR / "06b_daa_methods.R").read_text(encoding="utf-8")
        self.assertIn(
            "collection_year",
            r_code,
            "06b_daa_methods.R must explicitly guard collection_year as a categorical factor",
        )
        self.assertRegex(
            r_code,
            r"force_factor|categorical_covs|collection_year.*factor",
            "06b_daa_methods.R must force collection_year to factor() instead of numeric scaling",
        )

    def test_02_prjna642975_m2_includes_collection_year_and_new_sensitivity_frames(self):
        daa = load_module("run_multiverse_daa", SCRIPTS_DIR / "06_run_multiverse_daa.py")
        na_m2 = daa.prepare_metadata_frame("PRJNA642975", "M2_adjusted")
        self.assertEqual(
            na_m2["covariates"],
            ["host_age", "host_sex", "fastq_read_len_batch", "collection_year"],
            "PRJNA642975 M2 must include BOTH fastq_read_len_batch and collection_year (full rank 6/6)",
        )

        rev = load_module("run_revision_experiments", SCRIPTS_DIR / "09_run_revision_experiments.py")
        frames = rev.build_sensitivity_frames()
        # Year-matched 2019-only pure read-length contrast: 8 short_2019 vs 8 long_2019 (n=16)
        self.assertIn("PRJNA642975_ASD_2019_batch", frames)
        f19 = frames["PRJNA642975_ASD_2019_batch"]
        self.assertEqual(len(f19["rows"]), 16)
        self.assertEqual(sum(int(r["case_binary"]) for r in f19["rows"]), 8)

        # Read-length-matched short-only pure collection-year contrast: 29 (2018) vs 8 (2019) (n=37)
        self.assertIn("PRJNA642975_ASD_short_year", frames)
        fyr = frames["PRJNA642975_ASD_short_year"]
        self.assertEqual(len(fyr["rows"]), 37)
        self.assertEqual(sum(int(r["case_binary"]) for r in fyr["rows"]), 29)

        # Within-ASD batch contrast adjusted for collection_year + age + sex (n=45)
        self.assertIn("PRJNA642975_ASD_batch_year_adj", frames)
        fby = frames["PRJNA642975_ASD_batch_year_adj"]
        self.assertEqual(len(fby["rows"]), 45)
        self.assertIn("collection_year", fby["covariates"])

    def test_03_orthogonal_decomposition_all_15_pairs_rank_omega_and_3_blocks(self):
        vp = load_module(
            "variance_partitioning_and_plots",
            SCRIPTS_DIR / "07_variance_partitioning_and_plots.py",
        )
        # Verify ALL 15 two-way interaction pairs are defined for the 6 core axes
        self.assertTrue(
            hasattr(vp, "ALL_CORE_TWO_WAY_INTERACTIONS"),
            "07_variance_partitioning_and_plots.py must define ALL_CORE_TWO_WAY_INTERACTIONS (15 pairs)",
        )
        self.assertEqual(len(vp.ALL_CORE_TWO_WAY_INTERACTIONS), 15)

        # Verify rank-transformed eta^2 and omega^2 helper exists and sums identically to 1.0
        self.assertTrue(
            hasattr(vp, "partition_variance_with_robustness"),
            "07_variance_partitioning_and_plots.py must expose partition_variance_with_robustness",
        )
        rows = []
        for a, av in [("A1", -2.0), ("A2", 2.0)]:
            for b, bv in [("B1", -0.5), ("B2", 0.5)]:
                for c, cv in [("C1", -0.1), ("C2", 0.1)]:
                    rows.append({"fa": a, "fb": b, "fc": c, "v": av + bv + cv + (0.4 if a == "A1" and b == "B1" else 0.0)})
        out = vp.partition_variance_with_robustness(
            rows,
            factors=["fa", "fb", "fc"],
            value_col="v",
            interaction_pairs=[("fa", "fb"), ("fa", "fc"), ("fb", "fc")],
            require_balanced=True,
        )
        for key in ("eta2", "rank_eta2", "omega2"):
            self.assertIn(key, out)
        s_eta = sum(out["eta2"]["main_effects"].values()) + sum(out["eta2"]["interactions"].values()) + out["eta2"]["higher_order_residual"]
        s_rank = sum(out["rank_eta2"]["main_effects"].values()) + sum(out["rank_eta2"]["interactions"].values()) + out["rank_eta2"]["higher_order_residual"]
        self.assertAlmostEqual(s_eta, 1.0, places=10)
        self.assertAlmostEqual(s_rank, 1.0, places=10)

    def test_04_generated_statistical_audit_tables_exist_and_are_complete(self):
        # 1. PERMDISP (betadisper) across all 48 primary tables + sensitivity sub-cohorts
        bd_path = DAA_DIR / "betadisper_all_results.csv"
        self.assertTrue(bd_path.exists(), "Missing results/multiverse_daa/betadisper_all_results.csv")
        with bd_path.open("r", encoding="utf-8") as fh:
            bd_rows = list(csv.DictReader(fh))
        self.assertGreaterEqual(len(bd_rows), 240, "betadisper table incomplete")
        regimes = {r["regime"] for r in bd_rows}
        for req in (
            "PRJEB34168_full",
            "PRJNA642975_full",
            "PRJNA642975_250bp_only",
            "PRJNA642975_ASD_batch",
            "PRJNA642975_ASD_2019_batch",
            "PRJNA642975_ASD_short_year",
        ):
            self.assertIn(req, regimes, f"Missing betadisper regime: {req}")

        # 2. Taxon-level NA dropout audit
        na_path = DAA_DIR / "taxon_dropout_audit.csv"
        self.assertTrue(na_path.exists(), "Missing results/multiverse_daa/taxon_dropout_audit.csv")
        with na_path.open("r", encoding="utf-8") as fh:
            na_rows = list(csv.DictReader(fh))
        self.assertGreaterEqual(len(na_rows), 10)

        # 3. Tier 1 BioProject-clustered sensitivity JSON
        cl_path = RESULTS_DIR / "tier1_cluster_sensitivity.json"
        self.assertTrue(cl_path.exists(), "Missing results/tier1_cluster_sensitivity.json")
        cl = json.loads(cl_path.read_text(encoding="utf-8"))
        self.assertIn("tier1_bioproject_equal_weighted", cl)
        self.assertIn("xml_human_bioproject_equal_weighted", cl)

        # 4. 3-Block Orthogonal Variance Partitioning & summary JSON (native lfc primary)
        blk_path = DAA_DIR / "variance_partitioning_blocks.csv"
        self.assertTrue(blk_path.exists(), "Missing results/multiverse_daa/variance_partitioning_blocks.csv")
        with blk_path.open("r", encoding="utf-8") as fh:
            blk_rows = list(csv.DictReader(fh))
        blocks_seen = {r["block"] for r in blk_rows}
        for b in ("block1_core_6axis", "block2_4db_legacy", "block3_version_isolation"):
            self.assertIn(b, blocks_seen, f"Missing balanced orthogonal block: {b}")

        summary = json.loads((DAA_DIR / "multiverse_metrics_summary.json").read_text(encoding="utf-8"))
        for bp in ("PRJEB34168", "PRJNA642975"):
            coh = summary["cohorts"][bp]
            self.assertIn("lfc", coh["orthogonal_core_anova_pct"])
            self.assertIn("lfc_rank", coh["orthogonal_core_anova_pct"])
            self.assertIn("block2_4db_pct", coh)
            self.assertIn("block3_version_pct", coh)
            self.assertIn("within_db_survivorship_pct", coh)
            # Native lfc main + all 15 two-way + >=3-way residual must sum to ~100.0%
            tot_lfc = sum(coh["orthogonal_core_anova_pct"]["lfc"].values())
            self.assertAlmostEqual(tot_lfc, 100.0, delta=0.2)

    def test_05_unified_manuscript_reflects_phase9a_hardening_honestly(self):
        text = (MANUSCRIPT_DIR / "unified_manuscript.md").read_text(encoding="utf-8")
        # False rank-collinearity claim MUST be gone
        self.assertNotIn(
            "avoiding rank collinearity with collection year",
            text.lower(),
            "False 'rank collinearity with collection year' claim must be removed!",
        )
        # Required honest statistical disclosures
        for token in (
            "betadisper",
            "PERMDISP",
            "2019",
            "categorical",
            "rank-transformed",
            "descriptive",
            "singular",
            "pseudo_sens",
            "0.00087",
            "Cook",
            "BioProject-weighted",
        ):
            self.assertIn(
                token.lower(),
                text.lower(),
                f"unified_manuscript.md missing Phase 9A statistical disclosure token: '{token}'",
            )

    def test_06_b1_b6_r_engine_ancombc2_mask_and_linda_determinism(self):
        r_code = (SCRIPTS_DIR / "06b_daa_methods.R").read_text(encoding="utf-8")
        # B1: ANCOM-BC2 must mask p_value to NA where lfc is NA prior to BH-FDR
        self.assertRegex(
            r_code,
            r"p_v\[is\.na\([^\]]*lfc[^\]]*\)\]\s*<-\s*NA",
            "B1: 06b_daa_methods.R must mask ANCOM-BC2 p_v to NA where lfc is NA before p.adjust",
        )
        # B6: LinDA must NOT silently switch algorithm via requireNamespace("MicrobiomeStat")
        self.assertNotIn(
            'requireNamespace("MicrobiomeStat"',
            r_code,
            "B6: 06b_daa_methods.R must deterministically run closed-form LinDA without MicrobiomeStat auto-switch",
        )

    def test_07_b1_b3_ancombc2_fdr_clean_and_reml_diagnostic_logged(self):
        import gzip

        # B1: Zero ANCOM-BC2 rows with NA lfc may carry finite p_value or q_value
        bad_ancom = 0
        with gzip.open(DAA_DIR / "daa_all_results.tsv.gz", "rt", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["daa_method"] != "ANCOM-BC2":
                    continue
                lfc_na = str(r["lfc"]).strip().lower() in {"", "na", "nan"}
                p_na = str(r["p_value"]).strip().lower() in {"", "na", "nan"}
                q_na = str(r["q_value"]).strip().lower() in {"", "na", "nan"}
                if lfc_na and (not p_na or not q_na):
                    bad_ancom += 1
        self.assertEqual(
            bad_ancom,
            0,
            f"B1: Found {bad_ancom} ANCOM-BC2 rows with NA lfc but finite p_value/q_value!",
        )

        # B1: taxon_dropout_audit.csv must report na_p_rows == na_lfc_rows for ANCOM-BC2
        with (DAA_DIR / "taxon_dropout_audit.csv").open("r", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r["daa_method"] == "ANCOM-BC2":
                    self.assertEqual(
                        int(r["na_p_rows"]),
                        int(r["na_lfc_rows"]),
                        f"B1: taxon_dropout_audit mismatch for {r['bioproject']} {r['metadata_condition']}",
                    )

        # B3-2: Reproducible Phase 9A REML singularity diagnostic JSON must exist & stale CSV removed
        diag_path = DAA_DIR / "reml_singularity_diagnostic.json"
        self.assertTrue(diag_path.exists(), "B3-2: Missing results/multiverse_daa/reml_singularity_diagnostic.json")
        diag = json.loads(diag_path.read_text(encoding="utf-8"))
        self.assertIn("total_fits", diag)
        self.assertIn("total_singular", diag)
        self.assertGreater(diag["total_singular_pct"], 80.0)
        self.assertFalse(
            (DAA_DIR / "reml_variance_components.csv").exists(),
            "B3-2: Stale pre-Phase-9A reml_variance_components.csv must be removed",
        )

    def test_08_b2_b3_b4_b5_manuscript_and_submission_consistency(self):
        master = (MANUSCRIPT_DIR / "unified_manuscript.md").read_text(encoding="utf-8")
        # B2: PRJEB34168 M2 collection_year non-significance, df=4 null 6.25%, VIF 1.55, 2013 n=1
        for tok in ("6.25%", "0.395", "1.55", "27,345", "40 specifications", "Unadjusted"):
            self.assertIn(tok, master, f"B2/B3/B4: unified_manuscript.md missing '{tok}'")
        self.assertNotIn("40 pipelines", master, "B3-4: Stale '40 pipelines' error still present")
        self.assertNotIn("27,350–31,133", master, "B3-3: Stale '27,350–31,133' OTU range still present")
        self.assertNotIn("SD 1.05", master, "B3-1: Stale 'SD 1.05' pre-Phase-9A value still present")
        self.assertNotIn("SD 1.79", master, "B3-1: Stale 'SD 1.79' pre-Phase-9A value still present")

        # B5: GenAI disclosure date must be November–December 2026 across all 6 submission files & diff guide
        sub_files = [
            MANUSCRIPT_DIR / "submissions" / "gigascience_oup" / "manuscript_gigascience.md",
            MANUSCRIPT_DIR / "submissions" / "gigascience_oup" / "cover_letter_gigascience.md",
            MANUSCRIPT_DIR / "submissions" / "msystems_asm" / "manuscript_msystems.md",
            MANUSCRIPT_DIR / "submissions" / "msystems_asm" / "cover_letter_msystems.md",
            MANUSCRIPT_DIR / "submissions" / "microbiome_bmc" / "manuscript_microbiome.md",
            MANUSCRIPT_DIR / "submissions" / "microbiome_bmc" / "cover_letter_microbiome.md",
            MANUSCRIPT_DIR / "SUBMISSION_DIFF_GUIDE.md",
        ]
        for sf in sub_files:
            st = sf.read_text(encoding="utf-8")
            self.assertIn("November–December 2026", st, f"B5: {sf.name} missing 'November–December 2026'")

        dg = (MANUSCRIPT_DIR / "SUBMISSION_DIFF_GUIDE.md").read_text(encoding="utf-8")
        self.assertIn("Data Description", dg, "B5: SUBMISSION_DIFF_GUIDE.md must include GigaScience Data Description")
        self.assertIn("Availability of source code and requirements", dg, "B5: SUBMISSION_DIFF_GUIDE.md heading mismatch")
        self.assertNotIn("Background` / `Findings` / `Conclusions", dg, "B5: SUBMISSION_DIFF_GUIDE.md must match Background / Results / Conclusions")


if __name__ == "__main__":
    unittest.main()
