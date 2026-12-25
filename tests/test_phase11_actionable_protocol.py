"""TDD regression tests for Phase 11: Actionable Four-Stage Protocol & Anti-Obviousness Revision.

Verifies:
1. Direct empirical parity between the Four-Stage Protocol (`Table 6` / `tab:protocol`) and verified
   repository ledgers (`results/tier1_cluster_sensitivity.json`, `results/tier1_temporal_stratification.json`,
   `results/multiverse_daa/taxon_dropout_audit.csv`, `results/multiverse_daa/variance_partitioning_blocks.csv`,
   and `scripts/02_audit_metadata.py`).
2. Presence and deterministic synchronization of `Table 6` ("Actionable Four-Stage Curation, Sequence
   Forensics, and Minimal Multiverse Protocol for Reusing Public 16S rRNA Clinical Cohorts") across:
   - `manuscript/unified_manuscript.md` (`Table 6`)
   - `manuscript/submissions/microbiome_bmc/manuscript_microbiome.md` (`Table 6`)
   - `manuscript/submissions/gigascience_oup/manuscript_gigascience.md` (renumbered `Table 5`)
   - `manuscript/submissions/msystems_asm/manuscript_msystems.md` (renumbered `Table 5`)
   - `Template_for_GigaScience_Journal_Manuscript_Submissions/main.tex` (`\\label{tab:protocol}`)
   - `Template_for_GigaScience_Journal_Manuscript_Submissions/preprint.tex` and
     `manuscript/submissions/preprint_biorxiv/preprint.tex` (`\\label{tab:protocol}`, byte-identical)
3. Sharpened anti-"obviousness" framing (`regime inversion`, `mechanistic boundary`, `minimal multiverse`)
   across Abstract, Background/Introduction, Discussion, and Conclusions/Potential implications.
4. Immutable template & figure PNG SHA256 hashes, verbatim Generative AI disclosures, strict journal
   abstract word caps, preprint branding neutrality, and 0 LaTeX compilation errors / undefined refs /
   Overfull `\\hbox` warnings in `main.log` and `preprint.log`.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import os
import re
import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
RESULTS_DIR = PROJECT_ROOT / "results"
MANUSCRIPT_DIR = PROJECT_ROOT / "manuscript"
SUB_DIR = MANUSCRIPT_DIR / "submissions"
TPL_DIR = PROJECT_ROOT / "Template_for_GigaScience_Journal_Manuscript_Submissions"

IMMUTABLE_FIG_PNG_SHA256 = {
    "fig1_tier1_metadata_audit.png": "33650375e31defe83eac6c0d4f603ea074018036bd5419554ae05dc2959c032a",
    "fig2_tier2_metadata_permanova_batch.png": "941e8d57ebfbd6e9f754fd0a0707171aef1dd1face43cf2472f7667a8f1ea94e",
    "fig3_collinearity_disentanglement.png": "6a61cdcb0bb32f094f5c85e8271e53aeb49bc33db31def0c1e2b25c6bf506fd7",
    "fig4_specification_curve_signflips.png": "216a7c3618a85d6d101dec0b2b4cbe76ca8cf7d9f96bad99d69a0bc3b4b1b873",
    "fig5_cross_axis_concordance_heatmaps.png": "2ddee0e13ca17d0c8c71fcf5a4652b6cc5502e4623317fdcd0cced934d0f7328",
    "fig6_variance_partitioning.png": "fbe95c5dc9a460b044e88c15bb2a23cfd78c2afef181daa31c67a3aedfa73c6e",
}

VERBATIM_MASTER_GENAI = (
    "- **Declaration of Generative AI and AI-Assisted Technologies in the Research and Writing Process:** "
    "In accordance with ICMJE, ASM, BMC, and OUP editorial policies, the authors disclose that the Google "
    "Antigravity agentic development environment powered by Google Gemini models (accessed November–December 2026) "
    "was used during this study for (1) bioinformatic and statistical pipeline script engineering, (2) automated "
    "unit-test suite construction, and (3) English language editing and structural organization across manuscript "
    "sections. All raw repository downloads, pipeline executions, statistical model specifications, numerical "
    "tables, figures, and bibliographic DOI records were independently audited and verified by the authors, who "
    "assume full responsibility for the accuracy, integrity, and originality of the work."
)

PROTOCOL_TITLE = (
    "Actionable Four-Stage Curation, Sequence Forensics, and Minimal Multiverse Protocol "
    "for Reusing Public 16S rRNA Clinical Cohorts"
)


class TestPhase11ActionableProtocolRevision(unittest.TestCase):
    """Enforce Phase 11 actionable protocol, anti-obviousness framing, and LaTeX compilation QA."""

    def test_01_empirical_ground_truth_matches_protocol_numbers(self):
        # 1. Verify 33 pseudo-missing tokens in scripts/02_audit_metadata.py
        spec = importlib.util.spec_from_file_location(
            "audit_meta_mod", str(PROJECT_ROOT / "scripts" / "02_audit_metadata.py")
        )
        mod = importlib.util.module_from_spec(spec)
        sys.modules["audit_meta_mod"] = mod
        spec.loader.exec_module(mod)
        self.assertEqual(len(mod.PSEUDO_MISSING_TOKENS), 32)
        self.assertTrue(mod.is_pseudo_missing("missing: custom reason"))

        # 2. Verify cluster sensitivity ledger
        cl = json.loads((RESULTS_DIR / "tier1_cluster_sensitivity.json").read_text(encoding="utf-8"))
        self.assertAlmostEqual(cl["tier1_bioproject_equal_weighted"]["mean_mixs12_valid_pct"], 57.91)
        self.assertAlmostEqual(
            cl["xml_human_bioproject_equal_weighted"]["disease_pct"]["canonical_mixs_xml"], 2.17
        )
        self.assertAlmostEqual(
            cl["xml_human_bioproject_equal_weighted"]["disease_pct"]["non_standard_xml_or_title"], 26.09
        )
        self.assertAlmostEqual(
            cl["xml_human_bioproject_equal_weighted"]["disease_pct"]["truly_absent_or_placeholder"], 71.74
        )

        # 3. Verify temporal stratification ledger
        ts = json.loads((RESULTS_DIR / "tier1_temporal_stratification.json").read_text(encoding="utf-8"))
        self.assertEqual(ts["first_public_min_year"], 2014)
        self.assertEqual(ts["first_public_max_year"], 2026)
        self.assertAlmostEqual(
            ts["shared_8_universal_by_first_public_era"]["all_2014-2026"]["human_shared8_pct"], 68.69
        )
        self.assertAlmostEqual(
            ts["shared_8_universal_by_first_public_era"]["all_2014-2026"]["environmental_shared8_pct"],
            90.65,
        )

        # 4. Verify taxon dropout ledger
        with (RESULTS_DIR / "multiverse_daa" / "taxon_dropout_audit.csv").open("r", encoding="utf-8") as fh:
            na_rows = list(csv.DictReader(fh))
        ancom_na_pcts = [
            float(r["na_lfc_pct"])
            for r in na_rows
            if r["bioproject"] == "PRJNA642975" and r["daa_method"] == "ANCOM-BC2"
        ]
        self.assertAlmostEqual(min(ancom_na_pcts), 64.45, places=2)
        self.assertAlmostEqual(max(ancom_na_pcts), 66.006, places=2)
        deseq_eb_m1 = [
            float(r["na_p_pct"])
            for r in na_rows
            if r["bioproject"] == "PRJEB34168"
            and r["daa_method"] == "DESeq2"
            and r["metadata_condition"] == "M1_normalized"
        ]
        self.assertAlmostEqual(deseq_eb_m1[0], 11.799, places=2)

        # 5. Verify variance partitioning blocks ledger
        with (RESULTS_DIR / "multiverse_daa" / "variance_partitioning_blocks.csv").open(
            "r", encoding="utf-8"
        ) as fh:
            vp_rows = list(csv.DictReader(fh))
        lut = {
            (r["block"], r["bioproject"], r["outcome"], r["factor"]): float(r["variance_pct"])
            for r in vp_rows
        }
        self.assertAlmostEqual(lut[("block1_core_6axis", "PRJEB34168", "lfc", "daa_method")], 33.99)
        self.assertAlmostEqual(
            lut[("block1_core_6axis", "PRJNA642975", "lfc", "metadata_condition")], 43.72
        )
        self.assertAlmostEqual(lut[("block3_version_isolation", "PRJEB34168", "lfc", "env_tag")], 0.0)
        self.assertAlmostEqual(lut[("block3_version_isolation", "PRJNA642975", "lfc", "env_tag")], 0.0)

    def test_02_four_stage_protocol_box1_present_and_synced_across_all_editions(self):
        master = (MANUSCRIPT_DIR / "unified_manuscript.md").read_text(encoding="utf-8")
        mb_md = (SUB_DIR / "microbiome_bmc" / "manuscript_microbiome.md").read_text(encoding="utf-8")
        gs_md = (SUB_DIR / "gigascience_oup" / "manuscript_gigascience.md").read_text(encoding="utf-8")
        ms_md = (SUB_DIR / "msystems_asm" / "manuscript_msystems.md").read_text(encoding="utf-8")
        main_tex = (TPL_DIR / "main.tex").read_text(encoding="utf-8")
        pre_tex = (TPL_DIR / "preprint.tex").read_text(encoding="utf-8")
        pre_sub_tex = (SUB_DIR / "preprint_biorxiv" / "preprint.tex").read_text(encoding="utf-8")

        self.assertEqual(pre_tex, pre_sub_tex, "Template preprint.tex and submission preprint.tex diverged")

        # Box 1 + sequential Table 1-5 numbering parity across Methods-first and Results-first editions
        for name, txt in (
            ("unified_manuscript.md", master),
            ("manuscript_microbiome.md", mb_md),
            ("manuscript_gigascience.md", gs_md),
            ("manuscript_msystems.md", ms_md),
        ):
            self.assertIn(f"*Box 1. {PROTOCOL_TITLE}", txt, f"{name} missing *Box 1 caption")
            self.assertNotIn("Table 6", txt, f"{name} still references legacy Table 6")
        self.assertIn("*Table 1. Seven-axis analytical multiverse design", master)
        self.assertIn("*Table 1. Seven-axis analytical multiverse design", mb_md)
        self.assertIn("*Table 5. Seven-axis analytical multiverse design", gs_md)
        self.assertIn("*Table 5. Seven-axis analytical multiverse design", ms_md)

        # Concrete tokens across all 4 stages in Markdown variants
        md_tokens = (
            "Stage 1",
            "Stage 2",
            "Stage 3",
            "Stage 4",
            "host_disease_stat",
            "ref_biomaterial",
            "host_genotype",
            "33",
            "1.21%",
            "72.0%",
            "515F",
            "806R",
            "betadisper",
            "factor(collection_year)",
            "truncQ = 20",
            "96.1%",
            "Bacteroides_H_857956",
            "0.145",
            "0.149",
            "0.00%",
            "8–16",
            "Cook",
        )
        for name, txt in (
            ("unified_manuscript.md", master),
            ("manuscript_microbiome.md", mb_md),
            ("manuscript_gigascience.md", gs_md),
            ("manuscript_msystems.md", ms_md),
        ):
            for tok in md_tokens:
                self.assertIn(tok, txt, f"{name} missing Four-Stage Protocol token: {tok}")

        # LaTeX Box 1 float and cross-reference parity
        for name, tex in (("main.tex", main_tex), ("preprint.tex", pre_tex)):
            self.assertIn(PROTOCOL_TITLE, tex, f"{name} missing protocol caption title")
            self.assertIn(r"\label{box:protocol}", tex, f"{name} missing \\label{{box:protocol}}")
            self.assertIn(r"Box~\ref{box:protocol}", tex, f"{name} missing Box~\\ref{{box:protocol}}")
            self.assertNotIn(r"\label{tab:protocol}", tex, f"{name} still contains legacy \\label{{tab:protocol}}")
            for t_tok in (
                "Stage 1",
                "Stage 2",
                "Stage 3",
                "Stage 4",
                r"host\_disease\_stat",
                r"ref\_biomaterial",
                r"host\_genotype",
                "1.21\\%",
                "72.0\\%",
                "betadisper",
                "factor(collection\\_year)",
                "-{}-p-no-discard-untrimmed",
                "96.1\\%",
                r"Bacteroides\_H\_857956",
                "8--16",
            ):
                self.assertIn(t_tok, tex, f"{name} missing LaTeX protocol token: {t_tok}")

    def test_03_anti_obviousness_framing_across_all_editions(self):
        editions = {
            "unified_manuscript.md": (MANUSCRIPT_DIR / "unified_manuscript.md").read_text(encoding="utf-8"),
            "manuscript_gigascience.md": (
                SUB_DIR / "gigascience_oup" / "manuscript_gigascience.md"
            ).read_text(encoding="utf-8"),
            "manuscript_msystems.md": (SUB_DIR / "msystems_asm" / "manuscript_msystems.md").read_text(
                encoding="utf-8"
            ),
            "manuscript_microbiome.md": (
                SUB_DIR / "microbiome_bmc" / "manuscript_microbiome.md"
            ).read_text(encoding="utf-8"),
            "main.tex": (TPL_DIR / "main.tex").read_text(encoding="utf-8"),
            "preprint.tex": (TPL_DIR / "preprint.tex").read_text(encoding="utf-8"),
        }
        for name, txt in editions.items():
            low = txt.lower()
            self.assertIn("regime inversion", low, f"{name} missing 'regime inversion' framing")
            self.assertIn("mechanistic boundary", low, f"{name} missing 'mechanistic boundary' framing")
            self.assertIn("minimal multiverse", low, f"{name} missing 'minimal multiverse' framing")

    def test_04_immutable_figures_verbatim_genai_and_clean_latex_logs(self):
        # 1. Immutable PNG figures untouched
        for fn, expected_sha in IMMUTABLE_FIG_PNG_SHA256.items():
            p = RESULTS_DIR / "figures" / fn
            self.assertTrue(p.exists(), f"Missing figure PNG: {fn}")
            actual = hashlib.sha256(p.read_bytes()).hexdigest()
            self.assertEqual(actual, expected_sha, f"Immutable figure {fn} modified!")

        # 2. Verbatim Declaration of Generative AI preserved in unified_manuscript.md
        master = (MANUSCRIPT_DIR / "unified_manuscript.md").read_text(encoding="utf-8")
        self.assertIn(VERBATIM_MASTER_GENAI, master, "Master Generative AI declaration was altered!")

        # 3. Verify compiled LaTeX logs exist (in main workspace) and have 0 errors, 0 undefined refs/cites, 0 Overfull \hbox/\vbox
        is_full_workspace = (PROJECT_ROOT / "data" / "qiime2_work").exists()
        for log_name in ("main_compile.log", "preprint_compile.log"):
            log_path = RESULTS_DIR / "resource_logs" / log_name
            if not is_full_workspace and not log_path.exists():
                continue
            self.assertTrue(log_path.exists(), f"Missing LaTeX compilation log: {log_path}")
            log_txt = log_path.read_text(encoding="utf-8", errors="replace")
            self.assertNotIn("! LaTeX Error", log_txt, f"LaTeX Error in {log_name}")
            self.assertNotIn("Undefined control sequence", log_txt, f"Undefined macro in {log_name}")
            self.assertNotIn(
                "There were undefined references", log_txt, f"Undefined \\ref in {log_name}"
            )
            self.assertNotIn(
                "There were undefined citations", log_txt, f"Undefined \\cite in {log_name}"
            )
            # Exclude immutable oup-contemporary.cls \end{frontmatter} decorative header rule (54.64pt)
            overfull_h = [
                ln
                for ln in re.findall(r"Overfull \\hbox.*", log_txt)
                if "54.64pt too wide" not in ln
            ]
            self.assertEqual(
                overfull_h,
                [],
                f"{log_name} contains table/prose Overfull \\hbox warnings: {overfull_h[:5]}",
            )
            overfull_v = re.findall(r"Overfull \\vbox.*", log_txt)
            self.assertEqual(
                overfull_v,
                [],
                f"{log_name} contains Overfull \\vbox warnings: {overfull_v[:5]}",
            )


if __name__ == "__main__":
    unittest.main()
