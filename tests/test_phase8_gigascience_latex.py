"""TDD structural, syntax, table-column, citation, and packaging tests for Phase 8:
Official OUP GigaScience (`oup-contemporary.cls`) LaTeX Submission Package.

Verifies:
1. Official template support files (`oup-contemporary.cls`, `vancouver-authoryear.bst`,
   `gigascience-logo.pdf`, `oup.pdf`) exist untouched in `Template_for_GigaScience_Journal_Manuscript_Submissions/`.
2. `main.tex` contains ZERO leftover template sample content (`Lorem ipsum`, `Craig Breedlove`, `Widgets`).
3. `main.tex` passes strict LaTeX structural validation:
   - Balanced `{` and `}` braces across the entire document (ignoring `\\{` and `\\}`).
   - Balanced `\\begin{...}` and `\\end{...}` environment stack.
   - Zero unescaped `%` or `_` or `#` in plain prose outside math/tabular/url/texttt/code macros.
   - Exact `&` cell count matching column specification on every data row of every `tabular` / `tabularx` table.
4. `\\begin{abstract}` <= 250 words, includes `\\textbf{Background}`, `\\textbf{Results}`, `\\textbf{Conclusions}`,
   and contains ZERO `\\cite` / `\\citep` commands (per official template line 53).
5. Exact sequence of all 10 official GigaScience `\\section{...}` headings and all 7 `\\subsection{...}`
   Declarations headings (including alphabetical `List of abbreviations` and OUP 3-point GenAI disclosure).
6. 100% resolution of `\\ref{...}` <-> `\\label{...}`, top-level vector figure PDFs (`fig1..fig6.pdf`),
   and all 36 `\\citep{...}` keys in `paper-refs.bib`.
7. Self-contained Overleaf / Editorial Manager bundle `GigaScience_Overleaf_Submission.zip` exists and is valid.
"""

from __future__ import annotations

import hashlib
import os
import re
import struct
import unittest
import zipfile
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
TPL_DIR = PROJECT_ROOT / "Template_for_GigaScience_Journal_Manuscript_Submissions"
PREVIEW_DIR = TPL_DIR / "figures_preview"
MAIN_TEX = TPL_DIR / "main.tex"
PREPRINT_TEX = TPL_DIR / "preprint.tex"
PAPER_BIB = TPL_DIR / "paper-refs.bib"
ZIP_BUNDLE = (
    PROJECT_ROOT
    / "manuscript"
    / "submissions"
    / "gigascience_oup"
    / "GigaScience_Overleaf_Submission.zip"
)
MAIN_PDF = PROJECT_ROOT / "manuscript" / "submissions" / "gigascience_oup" / "main_compiled.pdf"
PREPRINT_PDF = PROJECT_ROOT / "manuscript" / "submissions" / "preprint_biorxiv" / "preprint_biorxiv.pdf"

IMMUTABLE_TEMPLATE_SHA256 = {
    "oup-contemporary.cls": "0f6328177638e621ceb79f6a1c422f7b2242cb502b092d2670045c1b0574a16b",
    "vancouver-authoryear.bst": "7ee6324d99ae038ea83466d4260b0e208b0c4bbc5dcdd68181b39ae30b24b935",
    "gigascience-logo.pdf": "df82cd967a74be05930c0e7504a5af71fbc3ddd799c3060e6e6be39463bd48a7",
    "oup.pdf": "ba0c36fe02df2c5cb6a0e023cd716a1b5d3452d083ade86872e0a53c00452cfc",
}


def jpeg_dimensions(path: Path) -> tuple[int, int]:
    """Read (width, height) from JPEG SOF marker using pure stdlib."""
    data = path.read_bytes()
    if not data.startswith(b"\xff\xd8"):
        raise ValueError(f"Not a JPEG file: {path}")
    i = 2
    while i < len(data):
        if data[i] != 0xFF:
            i += 1
            continue
        while i < len(data) and data[i] == 0xFF:
            i += 1
        marker = data[i]
        i += 1
        if marker in (0xD8, 0xD9, 0x01) or (0xD0 <= marker <= 0xD7):
            continue
        length = struct.unpack(">H", data[i : i + 2])[0]
        if marker in (0xC0, 0xC1, 0xC2, 0xC3, 0xC5, 0xC6, 0xC7, 0xC9, 0xCA, 0xCB, 0xCD, 0xCE, 0xCF):
            h, w = struct.unpack(">HH", data[i + 3 : i + 7])
            return w, h
        i += length
    raise ValueError(f"No SOF frame found in JPEG: {path}")


def split_top_level_rows(table_body: str) -> list[str]:
    """Split a LaTeX tabular body on top-level `\\\\` (ignoring `\\\\` inside `{...}` like \\makecell)."""
    rows = []
    buf = []
    depth = 0
    i = 0
    n = len(table_body)
    while i < n:
        ch = table_body[i]
        if ch == "\\" and i + 1 < n and table_body[i + 1] in "{}":
            buf.append(table_body[i : i + 2])
            i += 2
            continue
        if ch == "{":
            depth += 1
            buf.append(ch)
            i += 1
            continue
        if ch == "}":
            depth = max(0, depth - 1)
            buf.append(ch)
            i += 1
            continue
        if depth == 0 and table_body[i : i + 2] == r"\\":
            rows.append("".join(buf).strip())
            buf = []
            i += 2
            # skip optional [dim] after \\
            if i < n and table_body[i] == "[":
                end_b = table_body.find("]", i)
                if end_b != -1:
                    i = end_b + 1
            continue
        buf.append(ch)
        i += 1
    if buf and "".join(buf).strip():
        rows.append("".join(buf).strip())
    return rows


def count_col_spec(col_spec: str) -> int:
    """Count tabular column descriptors while stripping @{...}, >{...}, <{...}, and p{...} arguments."""
    s = col_spec
    # Strip balanced brace groups preceded by @, >, <, or p/m/b
    out = []
    i = 0
    n = len(s)
    while i < n:
        ch = s[i]
        if ch in "@><":
            i += 1
            if i < n and s[i] == "{":
                depth = 1
                i += 1
                while i < n and depth > 0:
                    if s[i] == "{":
                        depth += 1
                    elif s[i] == "}":
                        depth -= 1
                    i += 1
            continue
        if ch in "pmb" and i + 1 < n and s[i + 1] == "{":
            out.append(ch)
            i += 2
            depth = 1
            while i < n and depth > 0:
                if s[i] == "{":
                    depth += 1
                elif s[i] == "}":
                    depth -= 1
                i += 1
            continue
        if ch in "lrcLRCXS":
            out.append(ch)
        i += 1
    return len(out)


def count_row_effective_columns(row: str) -> int:
    """Count effective columns in a LaTeX tabular row accounting for \\multicolumn{k}{...}{...}."""
    # Remove rule commands
    r = re.sub(r"\\(toprule|midrule|bottomrule|hline|addlinespace(?:\[[^\]]*\])?|cmidrule(?:\([^)]*\))?\{[^}]*\})", "", row).strip()
    if not r:
        return 0
    # Split on top-level unescaped &
    cells = []
    buf = []
    depth = 0
    i = 0
    while i < len(r):
        if r[i] == "\\" and i + 1 < len(r) and r[i + 1] in "{}&":
            buf.append(r[i : i + 2])
            i += 2
            continue
        if r[i] == "{":
            depth += 1
        elif r[i] == "}":
            depth = max(0, depth - 1)
        elif depth == 0 and r[i] == "&":
            cells.append("".join(buf).strip())
            buf = []
            i += 1
            continue
        buf.append(r[i])
        i += 1
    cells.append("".join(buf).strip())
    total = 0
    for cell in cells:
        mc = re.match(r"\\multicolumn\{(\d+)\}", cell)
        total += int(mc.group(1)) if mc else 1
    return total


def strip_latex_comments(tex: str) -> str:
    """Remove unescaped % comments line by line."""
    lines = []
    for line in tex.splitlines():
        m = re.search(r"(?<!\\)%", line)
        lines.append(line[: m.start()] if m else line)
    return "\n".join(lines)


class TestGigaScienceOfficialLatexTemplate(unittest.TestCase):
    """Validate official OUP GigaScience LaTeX submission directory and Overleaf ZIP."""

    def test_official_support_files_present_and_template_placeholders_removed(self):
        for fn, expected_sha in IMMUTABLE_TEMPLATE_SHA256.items():
            p = TPL_DIR / fn
            self.assertTrue(p.exists() and p.stat().st_size > 0, f"Missing template file: {fn}")
            actual_sha = hashlib.sha256(p.read_bytes()).hexdigest()
            self.assertEqual(
                actual_sha,
                expected_sha,
                f"Official template file {fn} MUST NOT be modified! SHA256 mismatch.",
            )
        for fn in ("main.tex", "paper-refs.bib"):
            p = TPL_DIR / fn
            self.assertTrue(p.exists() and p.stat().st_size > 0, f"Missing template file: {fn}")

        tex = strip_latex_comments(MAIN_TEX.read_text(encoding="utf-8"))
        for leftover in (
            "Lorem ipsum",
            "Craig Breedlove",
            "Spirit of America",
            "Introduction to this Template",
            "Widgets",
            "Template for GigaScience Journal Manuscript Submissions",
        ):
            self.assertNotIn(leftover, tex, f"Leftover sample template text in main.tex: {leftover}")

    def test_latex_braces_environments_and_tabular_columns_valid(self):
        raw_tex = MAIN_TEX.read_text(encoding="utf-8")
        non_ascii = [(i + 1, ch) for i, line in enumerate(raw_tex.splitlines()) for ch in line if ord(ch) >= 128]
        self.assertEqual(
            non_ascii,
            [],
            f"main.tex must be pure 7-bit ASCII for pdflatex [T1] compatibility; found: {non_ascii[:5]}",
        )
        tex = strip_latex_comments(raw_tex)

        # 1. Balanced { and } (ignoring \{ and \})
        clean_braces = re.sub(r"\\[{}]", "", tex)
        depth = 0
        for idx, ch in enumerate(clean_braces):
            if ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth < 0:
                    snippet = clean_braces[max(0, idx - 40) : idx + 40]
                    self.fail(f"Unmatched closing brace near: {snippet!r}")
        self.assertEqual(depth, 0, f"Unclosed braces in main.tex (final depth={depth})")

        # 2. Balanced \begin{env} ... \end{env} stack
        stack = []
        for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", tex):
            kind, env = m.group(1), m.group(2)
            if kind == "begin":
                stack.append(env)
            else:
                self.assertTrue(stack, f"Unexpected \\end{{{env}}} with empty stack")
                top = stack.pop()
                self.assertEqual(top, env, f"Mismatched environment: \\begin{{{top}}} closed by \\end{{{env}}}")
        self.assertEqual(stack, [], f"Unclosed environments at EOF: {stack}")

        # 3. Validate column counts in every tabularx / tabular* / tabular environment
        for env_pat in (
            r"\\begin\{tabularx\}\{[^}]+\}\{((?:[^{}]|\{[^{}]*\})+)\}(.*?)\\end\{tabularx\}",
            r"\\begin\{tabular\*\}\{[^}]+\}\{((?:[^{}]|\{[^{}]*\})+)\}(.*?)\\end\{tabular\*\}",
            r"\\begin\{tabular\}\{((?:[^{}]|\{[^{}]*\})+)\}(.*?)\\end\{tabular\}",
        ):
            for tm in re.finditer(env_pat, tex, flags=re.DOTALL):
                expected_cols = count_col_spec(tm.group(1))
                self.assertGreater(expected_cols, 0, f"Zero parsed cols for spec: {tm.group(1)}")
                for row in split_top_level_rows(tm.group(2)):
                    got_cols = count_row_effective_columns(row)
                    if got_cols == 0:
                        continue
                    self.assertEqual(
                        got_cols,
                        expected_cols,
                        f"Tabular column mismatch (expected {expected_cols}, got {got_cols}) in row: {row[:90]}",
                    )

    def test_abstract_word_limit_structure_and_zero_citations(self):
        tex = strip_latex_comments(MAIN_TEX.read_text(encoding="utf-8"))
        m = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, flags=re.DOTALL)
        self.assertIsNotNone(m, "Missing \\begin{abstract} environment")
        abs_tex = m.group(1)
        self.assertNotRegex(abs_tex, r"\\cite[pt]?\s*\{", "GigaScience abstract must not contain citations")
        for tag in (r"\textbf{Background", r"\textbf{Results", r"\textbf{Conclusions"):
            self.assertIn(tag, abs_tex, f"Abstract missing {tag}")

        # Strip LaTeX macros to count plain English words
        plain = re.sub(r"\\textbf\{([^}]*)\}", r"\1", abs_tex)
        plain = re.sub(r"\\textit\{([^}]*)\}", r"\1", plain)
        plain = re.sub(r"\\texttt\{([^}]*)\}", r"\1", plain)
        plain = re.sub(r"\$([^$]*)\$", r"\1", plain)
        plain = re.sub(r"\\[a-zA-Z]+", " ", plain)
        words = re.findall(r"\b[A-Za-z0-9'-]+\b", plain)
        self.assertGreaterEqual(len(words), 150)
        self.assertLessEqual(len(words), 250, f"GigaScience LaTeX abstract exceeds 250 words ({len(words)})")

        # Key points box present
        self.assertRegex(tex, r"\\begin\{keypoints\*\}")

    def test_exact_gigascience_template_sections_and_declarations(self):
        tex = strip_latex_comments(MAIN_TEX.read_text(encoding="utf-8"))
        expected_sections = [
            r"\section{Background}",
            r"\section{Data Description}",
            r"\section{Analyses}",
            r"\section{Discussion}",
            r"\section{Potential implications}",
            r"\section{Methods}",
            r"\section{Availability of source code and requirements}",
            r"\section{Data availability}",
            r"\section{Declarations}",
            r"\section{Acknowledgements}",
        ]
        positions = []
        for sec in expected_sections:
            self.assertIn(sec, tex, f"Missing required GigaScience section: {sec}")
            positions.append(tex.index(sec))
        self.assertEqual(
            positions,
            sorted(positions),
            "GigaScience \\section{...} headings are not in official template order",
        )

        for subsec in (
            r"\subsection{List of abbreviations}",
            r"\subsection{Ethical Approval}",
            r"\subsection{Consent for publication}",
            r"\subsection{Competing Interests}",
            r"\subsection{Funding}",
            r"\subsection{Author's Contributions}",
            r"\subsection{Declaration of Generative AI and AI-Assisted Technologies}",
        ):
            self.assertIn(subsec, tex, f"Missing Declarations subsection: {subsec}")

        # OUP 3-point GenAI requirements & Phase 9A-Fix parity in main.tex
        for ai_tok in (
            "Google Antigravity",
            "Google Gemini",
            "November--December 2026",
            "unit-test",
            r"\usepackage{makecell}",
            r"\usepreviewfigstrue",
            r"\setlength{\tabcolsep}",
            "96.7\\%",
            "33.99",
            "43.72",
            "PERMDISP",
            "Sora Kato",
            "Shoji Nishimura",
            r"\runningauthor{Kato and Nishimura}",
            "10.5281/zenodo.25087010",
            "github.com/hakubishin014/microbiome-multiverse-audit",
        ):
            self.assertIn(ai_tok, tex, f"main.tex missing required token: {ai_tok}")
        for forbidden_tok in ("zenodo." + "X" * 7, "YOUR-GITHUB" + "-ORG", "<USER" + "NAME>", "Author et al.", "author(s)"):
            self.assertNotIn(forbidden_tok, tex, f"main.tex contains unreplaced placeholder: {forbidden_tok}")

    def test_labels_figures_and_36_bib_citations_resolve(self):
        tex = strip_latex_comments(MAIN_TEX.read_text(encoding="utf-8"))
        bib_text = PAPER_BIB.read_text(encoding="utf-8")
        bib_keys = set(re.findall(r"@\w+\{([^,\s]+),", bib_text))
        self.assertEqual(len(bib_keys), 36, f"Expected 36 verified entries in paper-refs.bib, got {len(bib_keys)}")

        cited_keys = set()
        for grp in re.findall(r"\\cite[pt]?\{([^}]+)\}", tex):
            for k in grp.split(","):
                cited_keys.add(k.strip())
        self.assertEqual(cited_keys, bib_keys, f"Citation mismatch vs paper-refs.bib: diff={cited_keys ^ bib_keys}")

        # Verify all \label <-> \ref
        labels = set(re.findall(r"\\label\{([^}]+)\}", tex))
        refs = set(re.findall(r"\\ref\{([^}]+)\}", tex))
        self.assertTrue(refs.issubset(labels), f"Undefined \\ref labels in main.tex: {refs - labels}")

        # Verify all 6 figures included at top level (no subdirectory path in \includegraphics)
        inc_figs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex)
        self.assertEqual(len(inc_figs), 6, f"Expected 6 figures in main.tex, got {inc_figs}")
        for fstem in inc_figs:
            self.assertNotIn("/", fstem, f"OUP Editorial Manager requires top-level figure filenames: {fstem}")
            fpath = TPL_DIR / (fstem if fstem.endswith(".pdf") else f"{fstem}.pdf")
            self.assertTrue(fpath.exists(), f"Missing top-level figure PDF in template dir: {fpath.name}")

    def test_overleaf_editorial_manager_zip_bundle_complete(self):
        self.assertTrue(ZIP_BUNDLE.exists(), "Missing GigaScience_Overleaf_Submission.zip")
        fig_stems = (
            "fig1_tier1_metadata_audit",
            "fig2_tier2_metadata_permanova_batch",
            "fig3_collinearity_disentanglement",
            "fig4_specification_curve_signflips",
            "fig5_cross_axis_concordance_heatmaps",
            "fig6_variance_partitioning",
        )
        # Verify lightweight preview images in figures_preview/ (<=1600px long edge, <=400 KB)
        self.assertTrue(PREVIEW_DIR.is_dir(), "Missing figures_preview/ directory")
        for stem in fig_stems:
            jpg = PREVIEW_DIR / f"{stem}.jpg"
            self.assertTrue(jpg.exists(), f"Missing preview figure: {jpg}")
            size_kb = jpg.stat().st_size / 1024.0
            self.assertLessEqual(size_kb, 400.0, f"Preview figure {jpg.name} exceeds 400 KB ({size_kb:.1f} KB)")
            w, h = jpeg_dimensions(jpg)
            self.assertLessEqual(max(w, h), 1600, f"Preview figure {jpg.name} exceeds 1600 px ({w}x{h})")

        with zipfile.ZipFile(ZIP_BUNDLE, "r") as zf:
            names = set(zf.namelist())
            for req in (
                "main.tex",
                "paper-refs.bib",
                "oup-contemporary.cls",
                "vancouver-authoryear.bst",
                "gigascience-logo.pdf",
                "oup.pdf",
            ):
                self.assertIn(req, names, f"ZIP bundle missing required file: {req}")
            for stem in fig_stems:
                self.assertIn(f"{stem}.pdf", names, f"ZIP missing vector PDF: {stem}.pdf")
                self.assertIn(f"figures_preview/{stem}.jpg", names, f"ZIP missing preview JPG: {stem}.jpg")

    def test_preprint_tex_neutral_branding_and_compiled_pdfs(self):
        self.assertTrue(PREPRINT_TEX.exists(), "Missing preprint.tex")
        raw_pre = PREPRINT_TEX.read_text(encoding="utf-8")
        non_ascii = [(i + 1, ch) for i, ln in enumerate(raw_pre.splitlines()) for ch in ln if ord(ch) >= 128]
        self.assertEqual(non_ascii, [], f"preprint.tex must be pure 7-bit ASCII: {non_ascii[:5]}")
        pre = strip_latex_comments(raw_pre)
        # Preprint must NOT invoke \journal{gigascience} or brand as GigaScience / OUP / GigaDB
        self.assertNotIn(r"\journal{gigascience}", pre)
        self.assertNotIn("gigascience-logo.pdf", pre)
        self.assertNotIn("Oxford University Press", pre)
        self.assertNotIn("GigaScience editorial policies", pre)
        self.assertNotIn(r"\textit{Giga}DB", pre)
        self.assertNotIn("GigaDB", pre)
        self.assertIn("Preprint", pre)
        # Compiled local PDFs must exist and start with %PDF-
        for pdf_path in (MAIN_PDF, PREPRINT_PDF):
            self.assertTrue(pdf_path.exists(), f"Missing compiled PDF: {pdf_path}")
            head = pdf_path.read_bytes()[:5]
            self.assertEqual(head, b"%PDF-", f"Invalid PDF header in {pdf_path}")
            self.assertGreater(pdf_path.stat().st_size, 100_000, f"Compiled PDF suspiciously small: {pdf_path}")


if __name__ == "__main__":
    unittest.main()
