"""TDD automated QA tests for Phase 5 English Manuscripts (`witten_skill.md`) & Reproducibility Package.

Verifies:
1. All `witten_skill.md` §5 prohibited regex patterns return 0 hits across `manuscript/*.md`:
   - Zero contractions
   - Zero informal sentence starters (And/But/So)
   - Zero run-on/direct-address tokens (etc., and so on, you, your)
   - Zero visual reference spacing errors (Fig.1, Figure1, Table1, `( Figure 1)`)
   - Zero overclaiming (`prove`, `proves`, `proved`, `proven`)
   - Zero direct questions or exclamation marks in body prose
   - Strict American English consistency (zero British spelling leaks)
2. Informative Abstract length within 150-300 words and 4-6 keywords present.
3. 100% BibTeX key resolution: every `[@key]` cited exists verbatim in `docs/references.bib`.
4. All referenced Figure files exist on disk (`results/figures/fig1..5.{png,pdf}`).
5. GitHub/Zenodo reproducibility package (`README.md`, `REPRODUCIBILITY.md`, `CHECKSUMS.sha256`)
   is present, internally consistent, and passes live SHA256 hash verification, with clean workspace root.
"""

import hashlib
import os
import re
import unittest
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
MANUSCRIPT_DIR = PROJECT_ROOT / "manuscript"
BIB_PATH = PROJECT_ROOT / "docs" / "references.bib"
FIG_DIR = PROJECT_ROOT / "results" / "figures"

MANUSCRIPT_FILES = [
    MANUSCRIPT_DIR / "unified_manuscript.md",
]


def strip_non_prose(md_text: str) -> str:
    """Strip fenced code blocks, Markdown tables, URLs, headings, and References section for prose QA."""
    # Remove fenced code blocks
    text = re.sub(r"```.*?```", "", md_text, flags=re.DOTALL)
    # Remove References section at the end (contains verbatim paper titles/journals)
    text = re.split(r"(?m)^##\s+References\b", text)[0]
    lines = []
    for line in text.splitlines():
        s = line.strip()
        if not s:
            lines.append("")
            continue
        if s.startswith(("#", "|", "![", "---", ">")):
            continue
        # Strip markdown links and inline code spans (may contain verbatim strings like 'not applicable')
        cleaned = re.sub(r"`[^`]+`", "CODE_TOKEN", line)
        cleaned = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", cleaned)
        cleaned = re.sub(r"\[@[^\]]+\]", "", cleaned)
        lines.append(cleaned)
    return "\n".join(lines)


def extract_abstract_prose(md_text: str) -> str:
    """Extract the prose body of the `## Abstract` section (excluding Keywords line)."""
    match = re.search(
        r"(?ms)^##\s+Abstract\s*\n(.*?)(?=^##\s+|\Z)", md_text
    )
    if not match:
        return ""
    body_lines = []
    for line in match.group(1).splitlines():
        if line.strip().lower().startswith(("**keywords", "keywords:")):
            continue
        body_lines.append(line)
    return "\n".join(body_lines).strip()


class TestWittenSkillManuscriptQA(unittest.TestCase):
    """Automated enforcement of witten_skill.md academic English & citation rules."""

    @classmethod
    def setUpClass(cls):
        cls.bib_keys = set(
            re.findall(r"@\w+\{([^,]+),", BIB_PATH.read_text(encoding="utf-8"))
        )

    def test_manuscripts_exist_and_meet_word_count_targets(self):
        self.assertGreaterEqual(len(self.bib_keys), 36, "Expected >=36 verified BibTeX entries")
        targets = {
            "unified_manuscript.md": 6000,
        }
        for path in MANUSCRIPT_FILES:
            self.assertTrue(path.exists(), f"Missing manuscript: {path}")
            text = path.read_text(encoding="utf-8")
            words = len(re.findall(r"\b[A-Za-z0-9'-]+\b", text))
            self.assertGreaterEqual(
                words,
                targets[path.name],
                f"{path.name} word count ({words}) below target ({targets[path.name]})",
            )

    def test_abstract_word_count_150_to_300_and_keywords(self):
        for path in MANUSCRIPT_FILES:
            text = path.read_text(encoding="utf-8")
            abs_text = extract_abstract_prose(text)
            self.assertTrue(abs_text, f"Missing Abstract section in {path.name}")
            word_count = len(re.findall(r"\b[A-Za-z0-9'-]+\b", abs_text))
            self.assertGreaterEqual(
                word_count, 150, f"{path.name} abstract too short ({word_count} words)"
            )
            self.assertLessEqual(
                word_count, 300, f"{path.name} abstract too long ({word_count} words)"
            )
            self.assertRegex(
                text,
                r"(?i)\*\*Keywords:\*\*",
                f"{path.name} missing Keywords line below Abstract",
            )

    def test_witten_skill_section5_prohibited_regex_patterns(self):
        prohibited = {
            "contractions": r"\b\w+n't\b|\b(it|that|there|we|they|he|she|what|who)'(s|re|ve|ll|d)\b",
            "informal_starters": r"(?:^|[.!?]\s+)(And|But|So)\b",
            "run_on_or_direct_address": r"\b(etc\.|and so on|you|your|yours)\b",
            "visual_spacing_errors": r"\b(Fig\.?\d|Figure\d|Table\d)\b|\(\s+(Fig|Figure|Table)",
            "overclaiming_prove": r"\b(prove|proves|proved|proven)\b",
            "british_spelling_leaks": r"\b(analyse|analysed|analysing|normalisation|normalise|normalised|faecal|faeces|modelling|harmonise|harmonised|harmonisation|organisation|characterise|characterised)\b",
            "direct_questions_or_exclamations": r"[?!]",
        }
        for path in MANUSCRIPT_FILES:
            prose = strip_non_prose(path.read_text(encoding="utf-8"))
            for rule_name, pattern in prohibited.items():
                flags = re.MULTILINE if rule_name == "informal_starters" else (re.IGNORECASE | re.MULTILINE)
                hits = list(re.finditer(pattern, prose, flags=flags))
                snippets = [
                    prose[max(0, m.start() - 25) : min(len(prose), m.end() + 25)].replace("\n", " ")
                    for m in hits[:5]
                ]
                self.assertEqual(
                    len(hits),
                    0,
                    f"{path.name} violated witten_skill rule '{rule_name}' ({len(hits)} hits): {snippets}",
                )

    def test_all_bibtex_citations_exist_in_references_bib(self):
        for path in MANUSCRIPT_FILES:
            text = path.read_text(encoding="utf-8")
            # Match Pandoc citation blocks like [@key1; @key2]
            cite_blocks = re.findall(r"\[(@[^\]]+)\]", text)
            self.assertGreaterEqual(len(cite_blocks), 10, f"Too few citations in {path.name}")
            cited_keys = set()
            for block in cite_blocks:
                for key in re.findall(r"@([a-zA-Z0-9_:-]+)", block):
                    cited_keys.add(key)
            missing = sorted(cited_keys - self.bib_keys)
            self.assertEqual(
                missing, [], f"{path.name} cites unknown BibTeX keys: {missing}"
            )

    def test_all_linked_figures_exist_on_disk(self):
        for path in MANUSCRIPT_FILES:
            text = path.read_text(encoding="utf-8")
            linked_figs = re.findall(r"results/figures/(fig\d+_[a-z0-9_]+\.png)", text)
            self.assertGreaterEqual(len(linked_figs), 2, f"Expected >=2 figures linked in {path.name}")
            for fn in linked_figs:
                self.assertTrue((FIG_DIR / fn).exists(), f"Missing PNG figure: {fn}")
                pdf_fn = fn.replace(".png", ".pdf")
                self.assertTrue((FIG_DIR / pdf_fn).exists(), f"Missing PDF figure: {pdf_fn}")


class TestReproducibilityPackageAndChecksums(unittest.TestCase):
    """Verify GitHub/Zenodo reproducibility documentation, root hygiene, and SHA256 ledger."""

    def test_reproducibility_docs_and_root_hygiene(self):
        readme = PROJECT_ROOT / "README.md"
        repro = PROJECT_ROOT / "REPRODUCIBILITY.md"
        checksums = PROJECT_ROOT / "CHECKSUMS.sha256"

        self.assertTrue(readme.exists(), "Missing README.md")
        self.assertTrue(repro.exists(), "Missing REPRODUCIBILITY.md")
        self.assertTrue(checksums.exists(), "Missing CHECKSUMS.sha256")
        self.assertFalse(
            (PROJECT_ROOT / "deblur.log").exists(),
            "Stray deblur.log must be archived under results/resource_logs/",
        )
        if (PROJECT_ROOT / "data" / "qiime2_work").exists():
            self.assertTrue(
                (PROJECT_ROOT / "results" / "resource_logs" / "deblur.log").exists(),
                "Expected archived results/resource_logs/deblur.log",
            )

        repro_text = repro.read_text(encoding="utf-8")
        for token in ("seed", "42", "qiime2-2026.10", "qiime2-2024.5", "daa-stats", "14 GB"):
            self.assertIn(token, repro_text, f"REPRODUCIBILITY.md missing required token: {token}")

    def test_sha256_checksums_verify_cleanly(self):
        checksums = PROJECT_ROOT / "CHECKSUMS.sha256"
        lines = [
            l.strip()
            for l in checksums.read_text(encoding="utf-8").splitlines()
            if l.strip() and not l.startswith("#")
        ]
        self.assertGreaterEqual(len(lines), 25, "Expected >=25 tracked files in CHECKSUMS.sha256")
        for line in lines:
            expected_hex, rel_path = line.split("  ", 1)
            target = PROJECT_ROOT / rel_path
            self.assertTrue(target.exists(), f"Checksummed file missing: {rel_path}")
            actual_hex = hashlib.sha256(target.read_bytes()).hexdigest()
            self.assertEqual(
                actual_hex,
                expected_hex,
                f"SHA256 mismatch for {rel_path}",
            )


if __name__ == "__main__":
    unittest.main()
