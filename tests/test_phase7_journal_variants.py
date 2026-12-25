"""TDD automated QA tests for Phase 7: Final 4-Point Polish & 3-Journal Submission Variants.

Verifies:
1. All 4 final scientific & packaging refinements across master and journal variants:
   - Replacement of 'fabricated community-wide dysbiosis' with 'severely inflated apparent community-wide dysbiosis'
   - Explicit discussion of 250 bp residual 4.40% Aitchison signal & Acinetobacter (+1.44 vs +4/-32) collinearity behavior
   - Exact installed R package versions (ALDEx2 v1.38.0, ANCOMBC v2.8.0, DESeq2 v1.46.0, vegan v2.7-5, lme4 v2.0-6)
     and closed-form R v4.4 implementations of LinDA & MaAsLin2
   - Streamlined Data Availability with GitHub URL & Zenodo DOI placeholders + updated daa_env_versions.txt
2. Exact formatting, word caps, section order, rendered [1]-[36] bibliography, and cover letters for:
   - mSystems (ASM): Unstructured Abstract <=250w, Importance <=150w, Results/Discussion before Materials and Methods
   - Microbiome (BMC): Structured Abstract (Background/Results/Conclusions) <=350w, no Importance, BMC Declarations
   - GigaScience (OUP): Structured Abstract (Background/Findings/Conclusions) <=250w, no Importance, OUP sections,
     and OUP 3-point GenAI disclosure in BOTH manuscript and cover letter
3. Zero witten_skill.md §5 regex violations across all 3 journal manuscripts + presence of SUBMISSION_DIFF_GUIDE.md.
"""

import os
import re
import unittest
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
MANUSCRIPT_DIR = PROJECT_ROOT / "manuscript"
SUB_DIR = MANUSCRIPT_DIR / "submissions"
ENV_LOG = PROJECT_ROOT / "results" / "resource_logs" / "daa_env_versions.txt"


def count_words(text: str) -> int:
    return len(re.findall(r"\b[A-Za-z0-9'-]+\b", text))


def extract_section(md_text: str, heading: str) -> str:
    pattern = rf"(?ms)^##\s+{re.escape(heading)}\s*\n(.*?)(?=^##\s+|\Z)"
    m = re.search(pattern, md_text)
    if not m:
        return ""
    lines = [
        ln
        for ln in m.group(1).splitlines()
        if not ln.strip().lower().startswith(("**keywords", "keywords:", "---"))
    ]
    return "\n".join(lines).strip()


def strip_non_prose_for_qa(md_text: str) -> str:
    text = re.sub(r"```.*?```", "", md_text, flags=re.DOTALL)
    text = re.split(r"(?m)^##\s+References\b", text)[0]
    out = []
    for line in text.splitlines():
        s = line.strip()
        if not s:
            out.append("")
            continue
        if s.startswith(("#", "|", "![", "---", ">")):
            continue
        cleaned = re.sub(r"`[^`]+`", "CODE_TOKEN", line)
        cleaned = re.sub(r"https?://\S+", "URL_TOKEN", cleaned)
        cleaned = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", cleaned)
        out.append(cleaned)
    return "\n".join(out)


class TestPhase7RefinementsAndJournalVariants(unittest.TestCase):
    """Verify scientific refinements and exact ASM / BMC / OUP submission packages."""

    def test_master_refinements_and_env_version_log(self):
        env_txt = ENV_LOG.read_text(encoding="utf-8")
        self.assertIn("1.38.0", env_txt)
        self.assertIn("2.8.0", env_txt)
        self.assertNotIn("ALDEx2           NOT_INSTALLED", env_txt)
        self.assertNotIn("ANCOMBC          NOT_INSTALLED", env_txt)

        master = (MANUSCRIPT_DIR / "unified_manuscript.md").read_text(encoding="utf-8")
        self.assertNotIn("fabricated community-wide dysbiosis", master.lower())
        self.assertIn("severely inflated apparent community-wide dysbiosis", master.lower())
        for required_token in (
            "4.40%",
            "Acinetobacter",
            "sign instability",
            "ALDEx2 v1.38.0",
            "ANCOMBC v2.8.0",
            "DESeq2 v1.46.0",
            "vegan v2.7-5",
            "lme4 v2.0-6",
            "closed-form",
            "https://github.com/hakubishin014/microbiome-multiverse-audit",
            "https://doi.org/10.5281/zenodo.25087010",
            "Sora Kato",
            "Shoji Nishimura",
        ):
            self.assertIn(required_token, master, f"Master manuscript missing token: {required_token}")
        self.assertNotIn("zenodo." + "X" * 7, master)
        self.assertNotIn("<USER" + "NAME>", master)
        self.assertNotIn("YOUR-GITHUB" + "-ORG", master)

    def test_msystems_asm_submission_package(self):
        ms_path = SUB_DIR / "msystems_asm" / "manuscript_msystems.md"
        cl_path = SUB_DIR / "msystems_asm" / "cover_letter_msystems.md"
        self.assertTrue(ms_path.exists(), "Missing mSystems manuscript")
        self.assertTrue(cl_path.exists(), "Missing mSystems cover letter")

        text = ms_path.read_text(encoding="utf-8")
        abs_body = extract_section(text, "Abstract")
        imp_body = extract_section(text, "Importance")

        # Unstructured Abstract <= 250 words
        for subhead in ("**Background:**", "**Results:**", "**Findings:**", "**Conclusions:**"):
            self.assertNotIn(subhead, abs_body, f"mSystems Abstract must be unstructured (found {subhead})")
        abs_w = count_words(abs_body)
        self.assertGreaterEqual(abs_w, 150)
        self.assertLessEqual(abs_w, 250, f"mSystems Abstract exceeds 250 words ({abs_w})")

        # Importance <= 150 words
        imp_w = count_words(imp_body)
        self.assertGreaterEqual(imp_w, 80)
        self.assertLessEqual(imp_w, 150, f"mSystems Importance exceeds 150 words ({imp_w})")

        # ASM section order: Introduction -> Results -> Discussion -> Materials and Methods
        i_intro = text.index("## Introduction")
        i_res = text.index("## Results")
        i_disc = text.index("## Discussion")
        i_meth = text.index("## Materials and Methods")
        self.assertTrue(
            i_intro < i_res < i_disc < i_meth,
            "mSystems requires Introduction -> Results -> Discussion -> Materials and Methods order",
        )
        self._assert_rendered_36_references(text, "manuscript_msystems.md")

    def test_microbiome_bmc_submission_package(self):
        mb_path = SUB_DIR / "microbiome_bmc" / "manuscript_microbiome.md"
        cl_path = SUB_DIR / "microbiome_bmc" / "cover_letter_microbiome.md"
        self.assertTrue(mb_path.exists(), "Missing Microbiome manuscript")
        self.assertTrue(cl_path.exists(), "Missing Microbiome cover letter")

        text = mb_path.read_text(encoding="utf-8")
        self.assertNotIn("## Importance", text, "Microbiome variant must omit Importance section")

        abs_body = extract_section(text, "Abstract")
        for subhead in ("**Background:**", "**Results:**", "**Conclusions:**"):
            self.assertIn(subhead, abs_body)
        abs_w = count_words(abs_body)
        self.assertGreaterEqual(abs_w, 150)
        self.assertLessEqual(abs_w, 350, f"Microbiome Abstract exceeds 350 words ({abs_w})")

        # BMC section order: Background -> Methods -> Results -> Discussion -> Conclusions -> Declarations
        i_bg = text.index("## Background")
        i_meth = text.index("## Methods")
        i_res = text.index("## Results")
        i_disc = text.index("## Discussion")
        i_conc = text.index("## Conclusions")
        i_decl = text.index("## Declarations")
        self.assertTrue(i_bg < i_meth < i_res < i_disc < i_conc < i_decl)
        self.assertIn("Availability of data and materials", text)
        self._assert_rendered_36_references(text, "manuscript_microbiome.md")

    def test_gigascience_oup_submission_package_and_3point_ai_disclosure(self):
        gs_path = SUB_DIR / "gigascience_oup" / "manuscript_gigascience.md"
        cl_path = SUB_DIR / "gigascience_oup" / "cover_letter_gigascience.md"
        self.assertTrue(gs_path.exists(), "Missing GigaScience manuscript")
        self.assertTrue(cl_path.exists(), "Missing GigaScience cover letter")

        text = gs_path.read_text(encoding="utf-8")
        cl_text = cl_path.read_text(encoding="utf-8")
        self.assertNotIn("## Importance", text, "GigaScience variant must omit Importance section")

        abs_body = extract_section(text, "Abstract")
        for subhead in ("**Background:**", "**Results:**", "**Conclusions:**"):
            self.assertIn(subhead, abs_body)
        abs_w = count_words(abs_body)
        self.assertGreaterEqual(abs_w, 150)
        self.assertLessEqual(abs_w, 250, f"GigaScience Abstract exceeds 250 words ({abs_w})")

        # OUP template section order: Background -> Data Description -> Analyses -> Discussion -> Potential implications -> Methods
        i_bg = text.index("## Background")
        i_dd = text.index("## Data Description")
        i_ana = text.index("## Analyses")
        i_disc = text.index("## Discussion")
        i_imp = text.index("## Potential implications")
        i_meth = text.index("## Methods")
        i_src = text.index("## Availability of source code and requirements")
        self.assertTrue(i_bg < i_dd < i_ana < i_disc < i_imp < i_meth < i_src)

        # Verify OUP 3-point GenAI disclosure in BOTH manuscript and cover letter
        for doc_name, doc_txt in [("manuscript_gigascience.md", text), ("cover_letter_gigascience.md", cl_text)]:
            for ai_token in ("Google Antigravity", "Google Gemini", "November–December 2026", "unit-test", "English"):
                self.assertIn(ai_token, doc_txt, f"OUP GenAI token '{ai_token}' missing in {doc_name}")

        self._assert_rendered_36_references(text, "manuscript_gigascience.md")

    def test_witten_skill_qa_across_all_variants_and_diff_guide(self):
        diff_guide = MANUSCRIPT_DIR / "SUBMISSION_DIFF_GUIDE.md"
        self.assertTrue(diff_guide.exists(), "Missing manuscript/SUBMISSION_DIFF_GUIDE.md")
        dg_txt = diff_guide.read_text(encoding="utf-8")
        for j in ("mSystems", "Microbiome", "GigaScience"):
            self.assertIn(j, dg_txt)

        prohibited = {
            "contractions": r"\b\w+n't\b|\b(it|that|there|we|they|he|she|what|who)'(s|re|ve|ll|d)\b",
            "informal_starters": r"(?:^|[.!?]\s+)(And|But|So)\b",
            "run_on_or_direct_address": r"\b(etc\.|and so on|you|your|yours)\b",
            "visual_spacing_errors": r"\b(Fig\.?\d|Figure\d|Table\d)\b|\(\s+(Fig|Figure|Table)",
            "overclaiming_prove": r"\b(prove|proves|proved|proven)\b",
            "british_spelling_leaks": r"\b(analyse|analysed|analysing|normalisation|normalise|normalised|faecal|faeces|modelling|harmonise|harmonised|harmonisation|organisation|characterise|characterised)\b",
            "direct_questions_or_exclamations": r"[?!]",
        }
        variant_files = [
            SUB_DIR / "msystems_asm" / "manuscript_msystems.md",
            SUB_DIR / "microbiome_bmc" / "manuscript_microbiome.md",
            SUB_DIR / "gigascience_oup" / "manuscript_gigascience.md",
        ]
        for vf in variant_files:
            prose = strip_non_prose_for_qa(vf.read_text(encoding="utf-8"))
            self.assertNotIn("fabricated community-wide dysbiosis", prose.lower())
            for rname, pat in prohibited.items():
                flags = re.MULTILINE if rname == "informal_starters" else (re.IGNORECASE | re.MULTILINE)
                hits = list(re.finditer(pat, prose, flags=flags))
                self.assertEqual(len(hits), 0, f"{vf.name} violated '{rname}': {[m.group(0) for m in hits[:4]]}")

    def _assert_rendered_36_references(self, text: str, label: str):
        self.assertNotIn("[@", text, f"{label} still contains unrendered [@key] citations")
        ref_sec = extract_section(text, "References")
        self.assertTrue(ref_sec, f"{label} missing ## References section")
        numbered = re.findall(r"(?m)^(\d+)\.\s+", ref_sec)
        self.assertEqual(len(numbered), 36, f"Expected 36 rendered references in {label}, got {len(numbered)}")
        self.assertIn("https://doi.org/", ref_sec)


if __name__ == "__main__":
    unittest.main()
