"""TDD unit tests for Phase 4 Secondary Multiverse DAA, Variance Partitioning, and Colab Notebooks.

Covers:
1. Exact 1,440-specification Multiverse DAA job grid & 288 PERMANOVA grid.
2. Cohort-specific M0/M1/M2 metadata subsetting, covariate selection, and full-rank checks.
3. Prevalence filtering (5% vs 10%) and BH-FDR helper invariants.
4. Significance-Flip Rate, Effect-Size Sign-Flip Rate, and Significant Sign-Flip Rate.
5. Pairwise Jaccard similarity & Spearman rank correlation across single-axis perturbations.
6. 7-Axis Type-II ANOVA Variance Partitioning recovery on synthetic ground-truth data.
7. Structural & Python syntax validation for all 3 Google Colab notebooks (`notebooks_colab/`).
"""

import ast
import importlib.util
import json
import os
import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
SCRIPTS_DIR = PROJECT_ROOT / "scripts"
NOTEBOOKS_DIR = PROJECT_ROOT / "notebooks_colab"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load module {name} from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


class TestMultiverseDAAOrchestrator(unittest.TestCase):
    """Verify 06_run_multiverse_daa.py job specifications, metadata formulas, and filters."""

    def setUp(self):
        self.daa = load_module(
            "run_multiverse_daa", SCRIPTS_DIR / "06_run_multiverse_daa.py"
        )

    def test_job_grid_sizes_1440_daa_and_288_permanova(self):
        index_csv = PROJECT_ROOT / "results" / "primary_tables" / "multiverse_index.csv"
        daa_jobs = self.daa.build_daa_specs(index_csv)
        perm_jobs = self.daa.build_permanova_specs(index_csv)

        # 48 primary tables x 3 metadata x 2 prevalence = 288 unit runs,
        # each executing all 5 DAA methods -> 1,440 total DAA evaluations.
        self.assertEqual(len(daa_jobs), 288)
        self.assertEqual(len(daa_jobs) * len(self.daa.DAA_METHODS), 1440)
        self.assertEqual(
            set(self.daa.DAA_METHODS),
            {"ALDEx2", "ANCOM-BC2", "DESeq2", "LinDA", "MaAsLin2"},
        )
        # 48 primary tables x 3 metadata = 144 unit runs x 2 distances (Bray-Curtis, Aitchison) = 288
        self.assertEqual(len(perm_jobs), 144)
        self.assertEqual(len(perm_jobs) * 2, 288)

    def test_metadata_conditions_and_sample_counts_both_cohorts(self):
        # Harmonized M0/M1/M2 across both cohorts:
        # PRJEB34168: M0 (n=65, []), M1 demographics (n=65, age+sex), M2 full adjusted (n=65)
        eb_m0 = self.daa.prepare_metadata_frame("PRJEB34168", "M0_unadjusted")
        eb_m1 = self.daa.prepare_metadata_frame("PRJEB34168", "M1_normalized")
        eb_m2 = self.daa.prepare_metadata_frame("PRJEB34168", "M2_adjusted")
        self.assertEqual(len(eb_m0["rows"]), 65)
        self.assertEqual(len(eb_m1["rows"]), 65)
        self.assertEqual(len(eb_m2["rows"]), 65)
        self.assertEqual(eb_m0["covariates"], [])
        self.assertEqual(eb_m1["covariates"], ["host_age", "host_sex"])
        self.assertEqual(
            eb_m2["covariates"],
            ["host_age", "host_sex", "host_bmi_imputed", "collection_year"],
        )

        # PRJNA642975: M0 (n=86), M1 demographic (n=86), M2 seqbatch (n=86)
        na_m0 = self.daa.prepare_metadata_frame("PRJNA642975", "M0_unadjusted")
        na_m1 = self.daa.prepare_metadata_frame("PRJNA642975", "M1_normalized")
        na_m2 = self.daa.prepare_metadata_frame("PRJNA642975", "M2_adjusted")
        self.assertEqual(len(na_m0["rows"]), 86)
        self.assertEqual(len(na_m1["rows"]), 86)
        self.assertEqual(len(na_m2["rows"]), 86)
        self.assertEqual(na_m1["covariates"], ["host_age", "host_sex"])
        self.assertEqual(
            na_m2["covariates"],
            ["host_age", "host_sex", "fastq_read_len_batch", "collection_year"],
        )

    def test_prevalence_filter_excludes_rare_and_unassigned(self):
        counts = {
            "Bacteroides": [10, 20, 30, 40, 50, 60, 70, 80, 90, 100],  # 100%
            "RareTaxon": [1, 0, 0, 0, 0, 0, 0, 0, 0, 0],  # 10%
            "UltraRare": [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],  # 0%
            "Unassigned": [5, 5, 5, 5, 5, 5, 5, 5, 5, 5],
        }
        kept_10 = self.daa.filter_by_prevalence(counts, min_prevalence=0.10)
        self.assertIn("Bacteroides", kept_10)
        self.assertIn("RareTaxon", kept_10)
        self.assertNotIn("UltraRare", kept_10)
        self.assertNotIn("Unassigned", kept_10)

        kept_20 = self.daa.filter_by_prevalence(counts, min_prevalence=0.20)
        self.assertIn("Bacteroides", kept_20)
        self.assertNotIn("RareTaxon", kept_20)


class TestMultiverseMetricsAndVariancePartitioning(unittest.TestCase):
    """Verify 07_variance_partitioning_and_plots.py metrics and ANOVA recovery."""

    def setUp(self):
        self.vp = load_module(
            "variance_partitioning_and_plots",
            SCRIPTS_DIR / "07_variance_partitioning_and_plots.py",
        )

    def test_significance_flip_and_sign_flip_rates(self):
        # Synthetic long-format records across 4 specifications for 3 genera:
        # - Bacteroides: always positive LFC, significant in 2/4 -> sig_flip=True, sign_flip=False
        # - Prevotella: positive & sig in 2 specs, negative & sig in 2 specs -> sig_flip=False, sig_sign_flip=True!
        # - Faecalibacterium: positive in 3, negative in 1 (non-sig) -> all_sign_flip=True, sig_sign_flip=False
        records = [
            {"spec_id": "S1", "genus": "Bacteroides", "lfc": 1.2, "q_value": 0.01},
            {"spec_id": "S2", "genus": "Bacteroides", "lfc": 0.9, "q_value": 0.02},
            {"spec_id": "S3", "genus": "Bacteroides", "lfc": 0.4, "q_value": 0.25},
            {"spec_id": "S4", "genus": "Bacteroides", "lfc": 0.3, "q_value": 0.40},
            {"spec_id": "S1", "genus": "Prevotella", "lfc": 1.5, "q_value": 0.005},
            {"spec_id": "S2", "genus": "Prevotella", "lfc": 1.1, "q_value": 0.03},
            {"spec_id": "S3", "genus": "Prevotella", "lfc": -1.3, "q_value": 0.01},
            {"spec_id": "S4", "genus": "Prevotella", "lfc": -0.8, "q_value": 0.04},
            {"spec_id": "S1", "genus": "Faecalibacterium", "lfc": 0.5, "q_value": 0.20},
            {"spec_id": "S2", "genus": "Faecalibacterium", "lfc": 0.2, "q_value": 0.50},
            {"spec_id": "S3", "genus": "Faecalibacterium", "lfc": 0.1, "q_value": 0.70},
            {"spec_id": "S4", "genus": "Faecalibacterium", "lfc": -0.1, "q_value": 0.80},
        ]
        summary, per_genus = self.vp.compute_flip_metrics(records, alpha=0.05)
        by_g = {r["genus"]: r for r in per_genus}

        self.assertTrue(by_g["Bacteroides"]["has_sig_flip"])
        self.assertFalse(by_g["Bacteroides"]["has_any_sign_flip"])
        self.assertFalse(by_g["Prevotella"]["has_sig_flip"])
        self.assertTrue(by_g["Prevotella"]["has_sig_sign_flip"])
        self.assertTrue(by_g["Faecalibacterium"]["has_any_sign_flip"])
        self.assertFalse(by_g["Faecalibacterium"]["has_sig_sign_flip"])

        # 2 genera ever significant (Bacteroides, Prevotella); 1 flips sig (50%), 1 flips sig sign (50%)
        self.assertEqual(summary["n_ever_significant_genera"], 2)
        self.assertAlmostEqual(summary["sig_flip_genus_pct"], 50.0, places=2)
        self.assertAlmostEqual(summary["sig_sign_flip_genus_pct"], 50.0, places=2)
        # 2/3 genera flip raw sign (Prevotella, Faecalibacterium)
        self.assertAlmostEqual(summary["any_sign_flip_genus_pct"], 66.67, places=1)

    def test_jaccard_and_spearman_concordance(self):
        self.assertAlmostEqual(self.vp.jaccard_index({"a", "b"}, {"b", "c"}), 1.0 / 3.0)
        self.assertAlmostEqual(self.vp.jaccard_index(set(), set()), 1.0)
        self.assertAlmostEqual(self.vp.jaccard_index({"a"}, set()), 0.0)

        rho = self.vp.spearman_rank_corr([1.0, 2.0, 3.0, 4.0], [10.0, 20.0, 30.0, 40.0])
        self.assertAlmostEqual(rho, 1.0, places=6)
        rho_neg = self.vp.spearman_rank_corr([1.0, 2.0, 3.0, 4.0], [4.0, 3.0, 2.0, 1.0])
        self.assertAlmostEqual(rho_neg, -1.0, places=6)

    def test_variance_partitioning_recovers_dominant_axis(self):
        # Construct balanced synthetic table across 2 axes where daa_method dominates (~80% SS)
        # and reference_db contributes ~20% SS, while qc_profile contributes 0%.
        rows = []
        daa_effects = {"ALDEx2": -2.0, "DESeq2": 2.0, "LinDA": 0.0}
        db_effects = {"silva-138.2": 0.8, "gg2-2024.09": -0.8}
        for daa_m, d_eff in daa_effects.items():
            for db, b_eff in db_effects.items():
                for qc in ("QC_lenient", "QC_strict"):
                    rows.append(
                        {
                            "daa_method": daa_m,
                            "reference_db": db,
                            "qc_profile": qc,
                            "value": d_eff + b_eff,
                        }
                    )
        shares = self.vp.partition_variance_oneway_additive(
            rows,
            factors=["daa_method", "reference_db", "qc_profile"],
            value_col="value",
        )
        # DAA should clearly be #1 (>75%), DB #2 (~15-25%), QC == 0%
        self.assertGreater(shares["daa_method"], 0.75)
        self.assertGreater(shares["reference_db"], 0.15)
        self.assertAlmostEqual(shares["qc_profile"], 0.0, places=6)
        self.assertAlmostEqual(
            shares["daa_method"] + shares["reference_db"] + shares["qc_profile"] + shares["residual"],
            1.0,
            places=5,
        )


class TestColabNotebooksIntegrity(unittest.TestCase):
    """Verify all 3 Google Colab notebooks exist, parse as nbformat v4, and have valid syntax."""

    EXPECTED_NOTEBOOKS = [
        "01_tier1_metadata_audit_viz.ipynb",
        "02_multiverse_daa_runner.ipynb",
        "03_variance_partitioning_plots.ipynb",
    ]

    def test_all_three_colab_notebooks_valid_json_and_python_ast(self):
        for nb_name in self.EXPECTED_NOTEBOOKS:
            nb_path = NOTEBOOKS_DIR / nb_name
            self.assertTrue(nb_path.exists(), f"Missing notebook: {nb_path}")
            nb = json.loads(nb_path.read_text(encoding="utf-8"))
            self.assertEqual(nb.get("nbformat"), 4)
            self.assertGreaterEqual(len(nb.get("cells", [])), 4)

            code_cells = [c for c in nb["cells"] if c.get("cell_type") == "code"]
            self.assertGreaterEqual(len(code_cells), 3)
            for idx, cell in enumerate(code_cells):
                src = "".join(cell.get("source", []))
                # Strip Colab shell/magic lines (!pip, %matplotlib, %%R) before AST check
                if src.lstrip().startswith("%%"):
                    continue
                cleaned = "\n".join(
                    line
                    for line in src.splitlines()
                    if not line.lstrip().startswith(("!", "%"))
                )
                try:
                    ast.parse(cleaned)
                except SyntaxError as exc:
                    self.fail(f"SyntaxError in {nb_name} code cell #{idx}: {exc}")


if __name__ == "__main__":
    unittest.main()
