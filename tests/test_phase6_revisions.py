"""TDD unit & QA tests for Phase 6 Peer-Review Resolution & Unified Flagship Manuscript.

Verifies:
1. Elimination of FWL-violating covariate residualization in `06b_daa_methods.R` and replacement
   with multivariable `MaAsLin2` (`TSS + LOG + LM`) across the 1,440-spec grid.
2. Harmonized `M1_normalized` (`host_age + host_sex` on full cohort n=65 / n=86) + collinearity
   sensitivity sub-cohorts (`PRJNA642975` 250bp-only n=49 & ASD-only n=45; `PRJEB34168` CC n=52).
3. Strictly orthogonal balanced full-factorial ANOVA (exact SS identity without rescaling,
   including explicit two-way interactions) + REML VCA output integrity.
4. Native BioSample XML `<SAMPLE_ATTRIBUTE>` four-state classifier (`09b_audit_biosample_xml_sample.py`).
5. Live programmatic DOI/metadata verification ledger (`results/reference_doi_audit.json`) for all 36 BibTeX entries.
6. Unified *Microbiome* / *mSystems* flagship manuscript (`manuscript/unified_manuscript.md`):
   - Split drafts archived cleanly under `manuscript/archive_split_drafts/`
   - Structured Abstract (`Background`, `Results`, `Conclusions`, 150-350 words) + `Importance` box (80-160 words)
   - Zero dev-log path leaks (`scripts/`, `.bioinfo_mamba`, `candidate_bioprojects.md`) in body sections
   - Explicit Generative AI disclosure in `Declarations`
   - All 6 figures (`fig1`..`fig6`) linked and present as PNG + PDF
"""

import importlib.util
import json
import os
import re
import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
SCRIPTS_DIR = PROJECT_ROOT / "scripts"
RESULTS_DIR = PROJECT_ROOT / "results"
MANUSCRIPT_DIR = PROJECT_ROOT / "manuscript"
BIB_PATH = PROJECT_ROOT / "docs" / "references.bib"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load module {name} from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


class TestPhase6StatisticalFixes(unittest.TestCase):
    """Verify Fix 1-5 statistical & pipeline revisions."""

    def test_r_engine_uses_maaslin2_and_eliminates_fwl_residualization(self):
        r_code = (SCRIPTS_DIR / "06b_daa_methods.R").read_text(encoding="utf-8")
        self.assertIn("MaAsLin2", r_code, "06b_daa_methods.R must implement multivariable MaAsLin2")
        self.assertNotIn(
            "lm.fit(cov_mm, y)$residuals",
            r_code,
            "FWL-violating two-stage covariate residualization must be removed from 06b_daa_methods.R",
        )

    def test_harmonized_m1_and_collinearity_subcohort_builders(self):
        daa = load_module("run_multiverse_daa", SCRIPTS_DIR / "06_run_multiverse_daa.py")
        self.assertEqual(
            set(daa.DAA_METHODS),
            {"ALDEx2", "ANCOM-BC2", "DESeq2", "LinDA", "MaAsLin2"},
        )
        eb_m1 = daa.prepare_metadata_frame("PRJEB34168", "M1_normalized")
        na_m1 = daa.prepare_metadata_frame("PRJNA642975", "M1_normalized")
        self.assertEqual(len(eb_m1["rows"]), 65)
        self.assertEqual(len(na_m1["rows"]), 86)
        self.assertEqual(eb_m1["covariates"], ["host_age", "host_sex"])
        self.assertEqual(na_m1["covariates"], ["host_age", "host_sex"])

        rev = load_module(
            "run_revision_experiments", SCRIPTS_DIR / "09_run_revision_experiments.py"
        )
        subcohorts = rev.build_sensitivity_frames()
        # 1A: 250 bp homogeneous sub-cohort (ASD n=8 vs NT n=41 -> n=49)
        c_250_unadj = subcohorts["PRJNA642975_250bp_unadjusted"]
        c_250_adj = subcohorts["PRJNA642975_250bp_age_sex"]
        self.assertEqual(len(c_250_unadj["rows"]), 49)
        self.assertEqual(sum(int(r["case_binary"]) for r in c_250_unadj["rows"]), 8)
        self.assertEqual(c_250_adj["covariates"], ["host_age", "host_sex"])

        # 1B: Within-ASD batch contrast (short 184-190bp n=37 vs 250bp n=8 -> n=45 ASD only)
        c_asd_unadj = subcohorts["PRJNA642975_ASD_batch_unadjusted"]
        c_asd_adj = subcohorts["PRJNA642975_ASD_batch_age_sex"]
        self.assertEqual(len(c_asd_unadj["rows"]), 45)
        self.assertEqual(sum(int(r["case_binary"]) for r in c_asd_unadj["rows"]), 37)
        self.assertEqual(c_asd_adj["covariates"], ["host_age", "host_sex"])

        # PRJEB34168 Complete-Case sensitivity (n=52 excluding 13 BMI-missing samples)
        cc_unadj = subcohorts["PRJEB34168_CC_unadjusted"]
        cc_adj = subcohorts["PRJEB34168_CC_adjusted"]
        self.assertEqual(len(cc_unadj["rows"]), 52)
        self.assertEqual(len(cc_adj["rows"]), 52)
        self.assertEqual(
            cc_adj["covariates"],
            ["host_age", "host_sex", "host_bmi", "collection_year"],
        )

    def test_exact_orthogonal_balanced_anova_no_rescaling(self):
        vp = load_module(
            "variance_partitioning_and_plots",
            SCRIPTS_DIR / "07_variance_partitioning_and_plots.py",
        )
        # Construct exact 3 x 2 x 2 balanced cube with known main effects + DAA x Metadata interaction
        daa_eff = {"ALDEx2": -1.5, "LinDA": 0.0, "MaAsLin2": 1.5}
        meta_eff = {"M0_unadjusted": 0.8, "M2_adjusted": -0.8}
        qc_eff = {"QC_lenient": 0.2, "QC_strict": -0.2}
        rows = []
        for d, de in daa_eff.items():
            for m, me in meta_eff.items():
                for q, qe in qc_eff.items():
                    inter = 0.6 if (d == "MaAsLin2" and m == "M0_unadjusted") else (
                        -0.6 if (d == "ALDEx2" and m == "M0_unadjusted") else 0.0
                    )
                    rows.append(
                        {
                            "daa_method": d,
                            "metadata_condition": m,
                            "qc_profile": q,
                            "value": de + me + qe + inter,
                        }
                    )
        res = vp.partition_variance_orthogonal_balanced(
            rows,
            factors=["daa_method", "metadata_condition", "qc_profile"],
            value_col="value",
            interaction_pairs=[("daa_method", "metadata_condition")],
            require_balanced=True,
        )
        # Raw eta^2 shares must sum identically to 1.0 without rescaling
        total_sum = (
            res["main_effects"]["daa_method"]
            + res["main_effects"]["metadata_condition"]
            + res["main_effects"]["qc_profile"]
            + res["interactions"]["daa_method:metadata_condition"]
            + res["higher_order_residual"]
        )
        self.assertAlmostEqual(total_sum, 1.0, places=12)
        self.assertGreater(res["main_effects"]["daa_method"], 0.55)
        # Exact analytical interaction SS = 8 * (0.3^2) = 0.72; SST = 34.80 -> 0.72 / 34.80
        self.assertAlmostEqual(
            res["interactions"]["daa_method:metadata_condition"], 0.72 / 34.80, places=12
        )
        self.assertAlmostEqual(res["higher_order_residual"], 0.0, places=12)

        # Unbalanced input must raise ValueError when require_balanced=True
        with self.assertRaises(ValueError):
            vp.partition_variance_orthogonal_balanced(
                rows[:-1],
                factors=["daa_method", "metadata_condition", "qc_profile"],
                value_col="value",
                require_balanced=True,
            )


class TestBioSampleXMLAndReferenceVerification(unittest.TestCase):
    """Verify native BioSample XML parser and live 36-entry BibTeX DOI verification."""

    def test_biosample_xml_four_state_classifier(self):
        xml_mod = load_module(
            "audit_biosample_xml_sample",
            SCRIPTS_DIR / "09b_audit_biosample_xml_sample.py",
        )
        xml_canonical = """<SAMPLE_SET><SAMPLE accession="SAMN001">
            <TITLE>Gut sample 1</TITLE>
            <SAMPLE_ATTRIBUTES>
                <SAMPLE_ATTRIBUTE><TAG>host_disease</TAG><VALUE>Crohn's disease</VALUE></SAMPLE_ATTRIBUTE>
                <SAMPLE_ATTRIBUTE><TAG>host_sex</TAG><VALUE>female</VALUE></SAMPLE_ATTRIBUTE>
            </SAMPLE_ATTRIBUTES>
        </SAMPLE></SAMPLE_SET>"""
        parsed_1 = xml_mod.classify_biosample_xml(xml_canonical, ena_disease="", ena_sex="female")
        self.assertEqual(parsed_1["disease_state"], "canonical_mixs_xml")
        self.assertEqual(parsed_1["sex_state"], "ena_indexed")

        xml_buried = """<SAMPLE_SET><SAMPLE accession="SAMN002">
            <TITLE>Fecal microbiota of ASD child</TITLE>
            <SAMPLE_ATTRIBUTES>
                <SAMPLE_ATTRIBUTE><TAG>host_genotype</TAG><VALUE>ASD</VALUE></SAMPLE_ATTRIBUTE>
                <SAMPLE_ATTRIBUTE><TAG>host_disease</TAG><VALUE>missing: not collected</VALUE></SAMPLE_ATTRIBUTE>
            </SAMPLE_ATTRIBUTES>
        </SAMPLE></SAMPLE_SET>"""
        parsed_2 = xml_mod.classify_biosample_xml(xml_buried, ena_disease="", ena_sex="")
        self.assertEqual(parsed_2["disease_state"], "non_standard_xml_or_title")

        xml_absent = """<SAMPLE_SET><SAMPLE accession="SAMN003">
            <TITLE>16S rRNA amplicon</TITLE>
            <SAMPLE_ATTRIBUTES>
                <SAMPLE_ATTRIBUTE><TAG>host_disease</TAG><VALUE>not applicable</VALUE></SAMPLE_ATTRIBUTE>
            </SAMPLE_ATTRIBUTES>
        </SAMPLE></SAMPLE_SET>"""
        parsed_3 = xml_mod.classify_biosample_xml(xml_absent, ena_disease="", ena_sex="")
        self.assertEqual(parsed_3["disease_state"], "truly_absent_or_placeholder")

    def test_all_bibtex_dois_programmatically_verified(self):
        bib_keys = set(
            re.findall(r"@\w+\{([^,\s]+),", BIB_PATH.read_text(encoding="utf-8"))
        )
        self.assertGreaterEqual(len(bib_keys), 36)
        self.assertIn("mallick2021maaslin2", bib_keys)

        audit_path = RESULTS_DIR / "reference_doi_audit.json"
        self.assertTrue(audit_path.exists(), "Missing results/reference_doi_audit.json")
        ledger = json.loads(audit_path.read_text(encoding="utf-8"))
        audited_keys = {entry["citekey"] for entry in ledger["entries"]}
        self.assertEqual(bib_keys, audited_keys)
        failed = [e["citekey"] for e in ledger["entries"] if not e.get("verified")]
        self.assertEqual(failed, [], f"Unverified BibTeX DOIs/metadata: {failed}")


class TestUnifiedManuscriptJournalReadiness(unittest.TestCase):
    """Verify unified Microbiome / mSystems manuscript structure, prose hygiene, and figures."""

    def test_split_drafts_archived_and_unified_manuscript_complete(self):
        unified = MANUSCRIPT_DIR / "unified_manuscript.md"
        self.assertTrue(unified.exists(), "Missing manuscript/unified_manuscript.md")
        self.assertFalse(
            (MANUSCRIPT_DIR / "paper_a_metadata_audit.md").exists(),
            "paper_a_metadata_audit.md must be moved to manuscript/archive_split_drafts/",
        )
        self.assertFalse(
            (MANUSCRIPT_DIR / "paper_b_multiverse_reproducibility.md").exists(),
            "paper_b_multiverse_reproducibility.md must be moved to manuscript/archive_split_drafts/",
        )
        self.assertTrue(
            (MANUSCRIPT_DIR / "archive_split_drafts" / "paper_a_metadata_audit.md").exists()
        )
        self.assertTrue(
            (MANUSCRIPT_DIR / "archive_split_drafts" / "paper_b_multiverse_reproducibility.md").exists()
        )

        text = unified.read_text(encoding="utf-8")
        words = len(re.findall(r"\b[A-Za-z0-9'-]+\b", text))
        self.assertGreaterEqual(words, 6000, f"Unified manuscript too short: {words} words")

        # Structured Abstract (Background / Results / Conclusions) + Importance box + AI disclosure
        for token in (
            "**Background:**",
            "**Results:**",
            "**Conclusions:**",
            "## Importance",
            "**Keywords:**",
            "## Declarations",
            "Generative AI",
        ):
            self.assertIn(token, text, f"Unified manuscript missing required section/token: {token}")

        # Verify zero dev-log leaks before "## Data and Code Availability" / "## Declarations"
        body_before_avail = re.split(
            r"(?m)^##\s+(?:Data and Code Availability|Declarations)\b", text
        )[0]
        for forbidden_leak in (
            "scripts/",
            "docs/candidate_bioprojects.md",
            ".bioinfo_mamba",
            "$HOME",
            "notebooks_colab/",
        ):
            self.assertNotIn(
                forbidden_leak,
                body_before_avail,
                f"Dev-log path '{forbidden_leak}' leaked into main manuscript prose!",
            )

        # Verify all 6 figures linked and present as both PNG and PDF
        linked = sorted(set(re.findall(r"results/figures/(fig\d+_[a-z0-9_]+\.png)", text)))
        self.assertEqual(len(linked), 6, f"Expected 6 unique figures linked, found: {linked}")
        for fn in linked:
            self.assertTrue((RESULTS_DIR / "figures" / fn).exists(), f"Missing {fn}")
            self.assertTrue(
                (RESULTS_DIR / "figures" / fn.replace(".png", ".pdf")).exists(),
                f"Missing PDF for {fn}",
            )


if __name__ == "__main__":
    unittest.main()
