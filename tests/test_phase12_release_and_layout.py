"""TDD verification suite for Phase 12:
Manuscript Typography Polish, Verified Authorship & DOI Integration, and Clean GitHub/Zenodo Release Packaging.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import tarfile
import unittest
from pathlib import Path

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
MANUSCRIPT_DIR = PROJECT_ROOT / "manuscript"
SUB_DIR = MANUSCRIPT_DIR / "submissions"
TPL_DIR = PROJECT_ROOT / "Template_for_GigaScience_Journal_Manuscript_Submissions"
BIB_PATH = PROJECT_ROOT / "docs" / "references.bib"
DOI_AUDIT_JSON = PROJECT_ROOT / "results" / "reference_doi_audit.json"

CONFIRMED_ZENODO_URL = "https://doi.org/10.5281/zenodo.25087010"
CONFIRMED_ZENODO_DOI = "10.5281/zenodo.25087010"
CONFIRMED_GITHUB_URL = "https://github.com/hakubishin014/microbiome-multiverse-audit"


class TestPhase12TypographyAndMetadata(unittest.TestCase):
    """Verify Box 1, Table 1-5 citation order, float controls, subheaders, authorship, and bibliography."""

    def test_01_verified_authorship_plural_grammar_and_confirmed_urls(self):
        targets = [
            MANUSCRIPT_DIR / "unified_manuscript.md",
            SUB_DIR / "gigascience_oup" / "manuscript_gigascience.md",
            SUB_DIR / "gigascience_oup" / "cover_letter_gigascience.md",
            SUB_DIR / "msystems_asm" / "manuscript_msystems.md",
            SUB_DIR / "msystems_asm" / "cover_letter_msystems.md",
            SUB_DIR / "microbiome_bmc" / "manuscript_microbiome.md",
            SUB_DIR / "microbiome_bmc" / "cover_letter_microbiome.md",
            MANUSCRIPT_DIR / "SUBMISSION_DIFF_GUIDE.md",
            TPL_DIR / "main.tex",
            TPL_DIR / "preprint.tex",
            PROJECT_ROOT / "README.md",
            PROJECT_ROOT / "REPRODUCIBILITY.md",
        ]
        for path in targets:
            self.assertTrue(path.exists(), f"Missing target file: {path}")
            txt = path.read_text(encoding="utf-8")
            for forbidden in (
                "zenodo." + "X" * 7,
                "YOUR-GITHUB" + "-ORG",
                "<USER" + "NAME>",
                "Author et al.",
                "author(s)",
                "[Corresponding Author Name",
                "corresponding.author" + "@institution.edu",
            ):
                self.assertNotIn(forbidden, txt, f"{path.name} still contains placeholder '{forbidden}'")

        for manuscript_path in (
            MANUSCRIPT_DIR / "unified_manuscript.md",
            SUB_DIR / "gigascience_oup" / "manuscript_gigascience.md",
            SUB_DIR / "msystems_asm" / "manuscript_msystems.md",
            SUB_DIR / "microbiome_bmc" / "manuscript_microbiome.md",
            TPL_DIR / "main.tex",
            TPL_DIR / "preprint.tex",
        ):
            txt = manuscript_path.read_text(encoding="utf-8")
            self.assertIn("Sora Kato", txt, f"{manuscript_path.name} missing Sora Kato")
            self.assertIn("Shoji Nishimura", txt, f"{manuscript_path.name} missing Shoji Nishimura")
            self.assertIn("0009-0006-7824-3266", txt, f"{manuscript_path.name} missing Sora Kato ORCID")
            self.assertIn("0000-0001-5975-2002", txt, f"{manuscript_path.name} missing Shoji Nishimura ORCID")
            self.assertIn("kickaha@waseda.jp", txt, f"{manuscript_path.name} missing correspondence email")
            self.assertIn(CONFIRMED_ZENODO_URL, txt, f"{manuscript_path.name} missing reserved Zenodo DOI")
            self.assertIn(CONFIRMED_GITHUB_URL, txt, f"{manuscript_path.name} missing confirmed GitHub URL")

        for tex_name in ("main.tex", "preprint.tex"):
            tex = (TPL_DIR / tex_name).read_text(encoding="utf-8")
            self.assertIn(r"\runningauthor{Kato and Nishimura}", tex)
            self.assertIn("S.K.", tex, f"{tex_name} missing S.K. CRediT initials")
            self.assertIn("S.N.", tex, f"{tex_name} missing S.N. CRediT initials")
            self.assertIn("The authors declare that they have no competing interests.", tex)
            self.assertIn(
                "This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.",
                tex,
            )

    def test_02_box1_and_strict_table1_to_table5_first_citation_order(self):
        # Verify Table 1..Table 5 appear in strict order of first citation in all 4 Markdown manuscripts
        md_files = [
            MANUSCRIPT_DIR / "unified_manuscript.md",
            SUB_DIR / "microbiome_bmc" / "manuscript_microbiome.md",
            SUB_DIR / "gigascience_oup" / "manuscript_gigascience.md",
            SUB_DIR / "msystems_asm" / "manuscript_msystems.md",
        ]
        for mf in md_files:
            txt = mf.read_text(encoding="utf-8")
            self.assertIn("Box 1", txt, f"{mf.name} missing Box 1 reference")
            self.assertNotRegex(txt, r"\bTable\s+6\b", f"{mf.name} still mentions Table 6")
            first_pos = []
            for idx in range(1, 6):
                m = re.search(rf"\bTable\s+{idx}\b", txt)
                self.assertIsNotNone(m, f"{mf.name} missing Table {idx}")
                first_pos.append(m.start())
            self.assertEqual(
                first_pos,
                sorted(first_pos),
                f"{mf.name} violates Table 1..5 first-citation order: {first_pos}",
            )

        # Verify LaTeX table labels appear in strict order of first \ref citation
        expected_tex_order = [
            "tab:mixs12",
            "tab:permanova",
            "tab:genera",
            "tab:varpart",
            "tab:design",
        ]
        for tex_name in ("main.tex", "preprint.tex"):
            tex = (TPL_DIR / tex_name).read_text(encoding="utf-8")
            self.assertIn(r"\begin{protocolbox*}", tex)
            self.assertIn(r"\begin{mdframed}", tex)
            self.assertIn(r"\label{box:protocol}", tex)
            for stage_sub in (
                "Target Data",
                "Quantitative Red-Flag Triggers",
                "Concrete Remediation",
            ):
                self.assertIn(stage_sub, tex, f"{tex_name} Box 1 missing structured label '{stage_sub}'")
            ref_positions = []
            for lbl in expected_tex_order:
                m = re.search(rf"\\ref\{{{re.escape(lbl)}\}}", tex)
                self.assertIsNotNone(m, f"{tex_name} missing \\ref{{{lbl}}}")
                ref_positions.append(m.start())
            self.assertEqual(
                ref_positions,
                sorted(ref_positions),
                f"{tex_name} table \\ref first-citation order is not sequential: {ref_positions}",
            )
            label_positions = [tex.index(rf"\label{{{lbl}}}") for lbl in expected_tex_order]
            self.assertEqual(
                label_positions,
                sorted(label_positions),
                f"{tex_name} table float placement order is not sequential Table 1..5",
            )

    def test_03_latex_float_spacing_underscore_wrapping_subheaders_and_preprint_header(self):
        for tex_name in ("main.tex", "preprint.tex"):
            tex = (TPL_DIR / tex_name).read_text(encoding="utf-8")
            # Float anti-crowding parameters
            self.assertIn(r"\setcounter{dbltopnumber}{1}", tex)
            self.assertIn(r"\renewcommand{\dbltopfraction}{0.68}", tex)
            self.assertIn(r"\renewcommand{\textfraction}{0.20}", tex)
            self.assertIn(r"\renewcommand{\floatpagefraction}{0.75}", tex)
            # Microtype & breakable underscore wrapping
            self.assertIn(r"\usepackage{microtype}", tex)
            self.assertIn(r"\allowbreak", tex)
            # Bibliography semicolon spacing fix
            self.assertIn(r"\newcommand{\urlprefix}", tex)
            # Remove Page 1 compile-date stamp & put each affiliation on its own line cleanly
            non_comment = "\n".join(ln for ln in tex.splitlines() if not ln.lstrip().startswith("%"))
            self.assertIn(r"\RenewEnviron{frontmatter}", non_comment)
            self.assertNotIn("Compiled on:", non_comment)
            self.assertIn("Draft manuscript prepared by the authors.", non_comment)
            self.assertIn(r"\renewcommand\AB@affilsepx{\par}", non_comment)
            # Table 2 & Table 3 full-width bold cohort subheaders (no repetitive row prefixes)
            self.assertIn(r"\multicolumn{8}{l}{\textbf{\texttt{PRJEB34168}", tex)
            self.assertIn(r"\multicolumn{8}{l}{\textbf{\texttt{PRJNA642975}", tex)
            self.assertIn(r"\multicolumn{6}{l}{\textbf{\texttt{PRJEB34168}", tex)
            self.assertIn(r"\multicolumn{6}{l}{\textbf{\texttt{PRJNA642975}", tex)
            self.assertNotIn(r"\texttt{PRJEB34168}: \textit{Coprococcus}", tex)
            self.assertNotIn(r"\texttt{PRJNA642975}: \textit{Bacteroides}", tex)
            self.assertIn(r"\addlinespace[3pt]", tex)

        # Verify preprint.tex Page 1 branding deduplication (no redundant right-hand Preprint cite-details box)
        pre_tex = (TPL_DIR / "preprint.tex").read_text(encoding="utf-8")
        self.assertNotIn("Preprint (Not Certified by Peer Review)", pre_tex)
        self.assertNotIn("Open-Access Research Manuscript", pre_tex)
        self.assertIn("Not Certified by Peer Review", pre_tex)
        self.assertIn(r"\papercat{Research Preprint}", pre_tex)

    def test_04_bibliography_audit_ref4_ref6_ref15_and_markdown_et_al(self):
        bib_raw = BIB_PATH.read_text(encoding="utf-8")
        audit = json.loads(DOI_AUDIT_JSON.read_text(encoding="utf-8"))
        by_key = {e["citekey"]: e for e in audit["entries"]}

        # Ref 4: Tierney et al. 2022 -> e3001556
        self.assertEqual(by_key["tierney2022vibration"]["doi"], "10.1371/journal.pbio.3001556")
        self.assertIn("pages   = {e3001556}", bib_raw)
        self.assertNotIn("23001556", bib_raw)

        # Ref 6: Ke et al. 2026 -> complete trailing -w in DOI
        self.assertEqual(by_key["ke2026fair"]["doi"], "10.1038/s41597-026-08224-w")
        self.assertIn("doi     = {10.1038/s41597-026-08224-w}", bib_raw)

        # Ref 15: Liu et al. 2023 -> 2023;14:1178744
        self.assertEqual(by_key["liu2023crc"]["doi"], "10.3389/fmicb.2023.1178744")
        gs_md = (SUB_DIR / "gigascience_oup" / "manuscript_gigascience.md").read_text(encoding="utf-8")
        self.assertIn("*PLOS Biology*. 2022;20(3):e3001556.", gs_md)
        self.assertIn("https://doi.org/10.1038/s41597-026-08224-w", gs_md)
        self.assertIn("*Frontiers in Microbiology*. 2023;14:1178744.", gs_md)
        self.assertNotIn("et al..", gs_md, "Double period 'et al..' must not appear in rendered references")


class TestPhase12PortabilityAndCleanReleaseBundles(unittest.TestCase):
    """Verify portable paths across codebase and clean GitHub & Zenodo staging bundles."""

    def test_01_zero_hardcoded_local_paths_in_code_and_docs(self):
        scan_dirs = ["scripts", "tests", "envs", "notebooks_colab"]
        scan_files = [PROJECT_ROOT / "README.md", PROJECT_ROOT / "REPRODUCIBILITY.md"]
        for d in scan_dirs:
            dp = PROJECT_ROOT / d
            if not dp.exists():
                continue
            for p in dp.rglob("*"):
                if p.is_file() and "__pycache__" not in p.parts and not p.name.startswith("."):
                    scan_files.append(p)

        forbidden_local = ("/Volumes/My" + " Passport", "/Users/" + "ebisan")
        for fpath in scan_files:
            if fpath.name == "12_build_clean_releases.py":
                continue
            txt = fpath.read_text(encoding="utf-8", errors="replace")
            for pat in forbidden_local:
                self.assertNotIn(
                    pat,
                    txt,
                    f"Hardcoded personal path '{pat}' found in {fpath.relative_to(PROJECT_ROOT)}",
                )

    def test_02_github_clean_and_zenodo_staging_bundles_verified(self):
        # When running inside github_clean itself, validate current tree; in main workspace, validate release_staging/
        if PROJECT_ROOT.name == "github_clean":
            gh_dir = PROJECT_ROOT
            is_outer_workspace = False
        else:
            staging_root = PROJECT_ROOT / "release_staging"
            self.assertTrue(staging_root.is_dir(), "Missing release_staging/ directory")
            gh_dir = staging_root / "github_clean"
            is_outer_workspace = True

        self.assertTrue(gh_dir.is_dir(), f"Missing GitHub clean directory: {gh_dir}")
        for req in ("README.md", "REPRODUCIBILITY.md", "LICENSE", ".gitignore", "CHECKSUMS.sha256"):
            self.assertTrue((gh_dir / req).is_file(), f"github_clean missing {req}")

        forbidden_exts = {".fastq", ".fq", ".qza", ".qzv", ".aux", ".log", ".out", ".bbl", ".blg", ".fls", ".fdb_latexmk"}
        forbidden_strings = ("/Volumes/My" + " Passport", "/Users/" + "ebisan", "zenodo." + "X" * 7, "YOUR-GITHUB" + "-ORG")
        max_gh_bytes = 50 * 1024 * 1024

        for p in gh_dir.rglob("*"):
            if not p.is_file():
                continue
            self.assertNotEqual(p.name, ".DS_Store", f".DS_Store leaked into {p}")
            self.assertNotIn("__pycache__", p.parts, f"__pycache__ leaked into {p}")
            self.assertNotIn(".git", p.parts, f".git leaked into {p}")
            self.assertFalse(p.name.endswith((".fastq.gz", ".fq.gz", ".synctex.gz")), f"Forbidden raw/temp file {p}")
            self.assertNotIn(p.suffix, forbidden_exts, f"Forbidden extension {p.suffix} in {p}")
            self.assertLessEqual(p.stat().st_size, max_gh_bytes, f"File > 50 MB in github_clean: {p} ({p.stat().st_size})")
            if p.suffix in {".py", ".R", ".sh", ".md", ".tex", ".bib", ".yml", ".json", ".jsonl", ".tsv", ".csv", ".txt", ".ipynb"}:
                if p.name == "12_build_clean_releases.py":
                    continue
                content = p.read_text(encoding="utf-8", errors="replace")
                for bad in forbidden_strings:
                    self.assertNotIn(bad, content, f"Leaked string '{bad}' inside github_clean/{p.relative_to(gh_dir)}")

        if not is_outer_workspace:
            return

        # Full Zenodo bundle + tarball checks in main workspace
        zn_dir = PROJECT_ROOT / "release_staging" / "zenodo_bundle"
        tar_path = PROJECT_ROOT / "release_staging" / "zenodo_archive_v1.0.0.tar.gz"
        tar_sha_path = PROJECT_ROOT / "release_staging" / "zenodo_archive_v1.0.0.tar.gz.sha256"
        self.assertTrue(zn_dir.is_dir(), "Missing release_staging/zenodo_bundle/")
        self.assertTrue(tar_path.is_file(), "Missing release_staging/zenodo_archive_v1.0.0.tar.gz")
        self.assertTrue(tar_sha_path.is_file(), "Missing release_staging/zenodo_archive_v1.0.0.tar.gz.sha256")

        # Every Data Availability promise must exist inside zenodo_bundle
        required_zenodo_paths = [
            "data/tier1_metadata/tier1_fetch_summary.json",
            "data/tier1_metadata/tier1_samples.jsonl",
            "data/tier1_metadata/tier1_samples.tsv",
            "results/tier1_audit_summary.json",
            "results/tier1_mixs12_by_cohort.csv",
            "results/tier1_lexical_entropy.csv",
            "results/tier1_cluster_sensitivity.json",
            "results/tier1_temporal_stratification.json",
            "results/tier1_temporal_stratification.csv",
            "results/tier1_biosample_xml_audit.json",
            "data/tier2_metadata/PRJEB34168/metadata_M0_raw.tsv",
            "data/tier2_metadata/PRJEB34168/metadata_M1_normalized.tsv",
            "data/tier2_metadata/PRJEB34168/metadata_M2_confounder_adjusted.tsv",
            "data/tier2_metadata/PRJNA642975/metadata_M0_raw.tsv",
            "data/tier2_metadata/PRJNA642975/metadata_M1_normalized.tsv",
            "data/tier2_metadata/PRJNA642975/metadata_M2_with_seqbatch.tsv",
            "results/primary_tables/multiverse_index.csv",
            "results/multiverse_daa/daa_all_results.tsv.gz",
            "results/multiverse_daa/permanova_all_results.csv",
            "results/multiverse_daa/betadisper_all_results.csv",
            "results/multiverse_daa/taxon_dropout_audit.csv",
            "results/multiverse_daa/reml_singularity_diagnostic.json",
            "results/sensitivity_experiments/sensitivity_permanova.csv",
            "results/sensitivity_experiments/sensitivity_benchmark_genera.csv",
            "results/sensitivity_experiments/sensitivity_summary.json",
            "notebooks_colab/01_tier1_metadata_audit_viz.ipynb",
            "notebooks_colab/02_multiverse_daa_runner.ipynb",
            "notebooks_colab/03_variance_partitioning_plots.ipynb",
            "REPRODUCIBILITY.md",
            "LICENSE",
            "CHECKSUMS.sha256",
            "MANIFEST.tsv",
            "ZENODO_METADATA.json",
        ]
        for rel in required_zenodo_paths:
            self.assertTrue((zn_dir / rel).is_file(), f"zenodo_bundle missing Data Availability item: {rel}")

        # Verify all 48 primary canonical genus, 48 raw genus, and 48 ASV matrices exist in zenodo_bundle
        eb_dir = zn_dir / "results" / "primary_tables" / "PRJEB34168"
        na_dir = zn_dir / "results" / "primary_tables" / "PRJNA642975"
        canon_genus = [
            p
            for d in (eb_dir, na_dir)
            for p in d.glob("*_genus_counts.tsv")
            if not p.name.endswith("_raw_genus_counts.tsv")
        ]
        raw_genus = [p for d in (eb_dir, na_dir) for p in d.glob("*_raw_genus_counts.tsv")]
        asv_tables = [p for d in (eb_dir, na_dir) for p in d.glob("*_asv_counts.tsv")]
        self.assertEqual(len(canon_genus), 48, "Expected 48 canonical genus count matrices in Zenodo bundle")
        self.assertEqual(len(raw_genus), 48, "Expected 48 raw genus count matrices in Zenodo bundle")
        self.assertEqual(len(asv_tables), 48, "Expected 48 exported ASV count matrices in Zenodo bundle")

        # Validate ZENODO_METADATA.json
        zmeta = json.loads((zn_dir / "ZENODO_METADATA.json").read_text(encoding="utf-8"))
        self.assertEqual(zmeta["doi"], CONFIRMED_ZENODO_DOI)
        creators = [c["name"] for c in zmeta["creators"]]
        self.assertIn("Kato, Sora", creators)
        self.assertIn("Nishimura, Shoji", creators)
        self.assertIn(CONFIRMED_GITHUB_URL, json.dumps(zmeta))

        # Validate tarball SHA256 and archive readability
        recorded_sha = tar_sha_path.read_text(encoding="utf-8").split()[0]
        actual_sha = hashlib.sha256(tar_path.read_bytes()).hexdigest()
        self.assertEqual(actual_sha, recorded_sha, "zenodo_archive_v1.0.0.tar.gz SHA256 mismatch")
        with tarfile.open(tar_path, "r:gz") as tf:
            members = tf.getnames()
            self.assertGreater(len(members), 200, "Zenodo tar.gz has unexpectedly few members")


if __name__ == "__main__":
    unittest.main()
