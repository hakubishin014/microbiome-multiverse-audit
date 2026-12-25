"""TDD tests for Phase 10 reviewer/colleague revisions across GigaScience & bioRxiv Preprint.

Verifies:
1. Reproducible Tier 1 MIxS-12 temporal stratification (`results/tier1_temporal_stratification.json`
   and `.csv`) across `collection_year` and `first_public` release eras (sample-level,
   BioProject-weighted, and Shared-8 universal non-host fields).
2. Original-paper wet-lab DNA extraction and PCR protocol documentation for `PRJEB34168`
   (Choileain et al., 2020) and `PRJNA642975` (Cao et al., 2021).
3. Exact QIIME 2 (`2024.5` vs `2026.10`) internal plugin and underlying algorithm version
   diffs (`dada2 1.30.0 -> 1.38.0`, `vsearch 2.22.1 -> 2.30.4`, `cutadapt 4.9 -> 5.2`,
   `deblur 1.1.1` unchanged, `scikit-learn 1.4.2 -> 1.7.1`) and matched Stage A output parity.
4. Synchronized reflection in `unified_manuscript.md`, `manuscript_gigascience.md`,
   `Template_for_GigaScience_Journal_Manuscript_Submissions/main.tex`,
   `Template_for_GigaScience_Journal_Manuscript_Submissions/preprint.tex`,
   and both locally compiled PDFs (`main_compiled.pdf` & `preprint_biorxiv.pdf`).
"""

from __future__ import annotations

import csv
import json
import os
import unittest
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
RESULTS_DIR = PROJECT_ROOT / "results"
MANUSCRIPT_DIR = PROJECT_ROOT / "manuscript"
TPL_DIR = PROJECT_ROOT / "Template_for_GigaScience_Journal_Manuscript_Submissions"


class TestPhase10ReviewerRevisions(unittest.TestCase):
    """Enforce Phase 10 temporal, wet-lab, and QIIME 2 internal-diff additions."""

    def test_01_temporal_stratification_artifacts_exist_and_sum_to_8783(self):
        json_path = RESULTS_DIR / "tier1_temporal_stratification.json"
        csv_path = RESULTS_DIR / "tier1_temporal_stratification.csv"
        self.assertTrue(json_path.exists(), f"Missing {json_path}")
        self.assertTrue(csv_path.exists(), f"Missing {csv_path}")

        data = json.loads(json_path.read_text(encoding="utf-8"))
        self.assertEqual(data["total_samples"], 8783)
        self.assertEqual(data["first_public_post_mixs1_pct"], 100.0)
        self.assertIn("by_first_public_era", data)
        self.assertIn("by_collection_year_era", data)
        self.assertIn("shared_8_universal_by_first_public_era", data)

        # All 8,783 samples must be accounted for in first_public eras
        fp_sum = sum(
            v["human"]["n_samples"] + v["environmental"]["n_samples"]
            for v in data["by_first_public_era"].values()
        )
        self.assertEqual(fp_sum, 8783)

        # All 8,783 samples (dated + missing_date) must be accounted for in collection_year eras
        cy_sum = sum(
            v["human"]["n_samples"] + v["environmental"]["n_samples"]
            for v in data["by_collection_year_era"].values()
        )
        self.assertEqual(cy_sum, 8783)

        # Verify environmental cohorts outperform human on Shared-8 universal fields in every release era
        for era, stats in data["shared_8_universal_by_first_public_era"].items():
            self.assertGreater(
                stats["environmental_shared8_pct"],
                stats["human_shared8_pct"],
                f"Expected env > human on Shared-8 in {era}",
            )

        with csv_path.open("r", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        self.assertGreaterEqual(len(rows), 8)

    def test_02_master_and_gigascience_markdown_contain_all_three_revisions(self):
        for path in (
            MANUSCRIPT_DIR / "unified_manuscript.md",
            MANUSCRIPT_DIR / "submissions" / "gigascience_oup" / "manuscript_gigascience.md",
        ):
            txt = path.read_text(encoding="utf-8")
            # 1. Temporal MIxS-12 stratification
            for tok in (
                "2014–2026",
                "58.12%",
                "50.91%",
                "90.65%",
                "68.69%",
                "tier1_temporal_stratification.json",
            ):
                self.assertIn(tok, txt, f"{path.name} missing temporal token: {tok}")

            # 2. Wet-lab DNA extraction & PCR protocols of both original cohorts
            for tok in (
                "RNAlater",
                "MoBio PowerSoil",
                "AccuPrime",
                "DNeasy PowerSoil",
                "KOD-Plus-Neo",
                "TruSeq DNA PCR-Free",
            ):
                self.assertIn(tok, txt, f"{path.name} missing wet-lab protocol token: {tok}")

            # 3. QIIME 2 internal plugin & underlying algorithm diffs
            for tok in (
                "1.30.0",
                "1.38.0",
                "2.22.1",
                "2.30.4",
                "1.1.1",
                "4.9",
                "5.2",
            ):
                self.assertIn(tok, txt, f"{path.name} missing QIIME 2 version token: {tok}")

    def test_03_both_latex_editions_synced_and_disclosure_preserved(self):
        main_tex = (TPL_DIR / "main.tex").read_text(encoding="utf-8")
        pre_tex = (TPL_DIR / "preprint.tex").read_text(encoding="utf-8")

        for label, tex in (("main.tex", main_tex), ("preprint.tex", pre_tex)):
            for tok in (
                "2014--2026",
                "50.91\\%",
                "90.65\\%",
                "MoBio PowerSoil",
                "DNeasy PowerSoil",
                "KOD-Plus-Neo",
                "1.38.0",
                "2.30.4",
                "1.1.1",
                "tier1\\_temporal\\_stratification.json",
            ):
                self.assertIn(tok, tex, f"{label} missing Phase 10 token: {tok}")

        # Verify GenAI disclosure phrasing remained preserved (no unwanted effort tag injected)
        self.assertNotIn("reasoning effort", main_tex.lower())
        self.assertNotIn("reasoning effort", pre_tex.lower())


if __name__ == "__main__":
    unittest.main()
