#!/usr/bin/env python3
"""Deterministically build submission-ready packages for mSystems, Microbiome, and GigaScience.

Reads canonical `manuscript/unified_manuscript.md` and `docs/references.bib` (36 DOI-verified entries)
to generate:
1. `manuscript/submissions/msystems_asm/` (`manuscript_msystems.md`, `cover_letter_msystems.md`)
2. `manuscript/submissions/microbiome_bmc/` (`manuscript_microbiome.md`, `cover_letter_microbiome.md`)
3. `manuscript/submissions/gigascience_oup/` (`manuscript_gigascience.md`, `cover_letter_gigascience.md`)
4. `manuscript/SUBMISSION_DIFF_GUIDE.md` (side-by-side structural, word-count, and policy comparison)
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Dict, List, Tuple

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
MASTER_MD = PROJECT_ROOT / "manuscript" / "unified_manuscript.md"
BIB_PATH = PROJECT_ROOT / "docs" / "references.bib"
SUB_DIR = PROJECT_ROOT / "manuscript" / "submissions"
DIFF_GUIDE = PROJECT_ROOT / "manuscript" / "SUBMISSION_DIFF_GUIDE.md"

LATEX_ACCENTS = [
    (r"\{\\'a\}|\\'a", "á"),
    (r"\{\\'e\}|\\'e", "é"),
    (r"\{\\'i\}|\\'\\i|\\'i", "í"),
    (r"\{\\'o\}|\\'o", "ó"),
    (r"\{\\'u\}|\\'u", "ú"),
    (r"\{\\\"a\}|\\\"a", "ä"),
    (r"\{\\\"o\}|\\\"o", "ö"),
    (r"\{\\\"u\}|\\\"u", "ü"),
    (r"\{\\c\{c\}\}|\\c\{c\}", "ç"),
    (r"\{\\o\}|\\o\b", "ø"),
]


def _clean_latex(text: str) -> str:
    s = text
    for pat, rep in LATEX_ACCENTS:
        s = re.sub(pat, rep, s)
    s = s.replace("{", "").replace("}", "").replace("--", "–")
    return re.sub(r"\s+", " ", s).strip()


def parse_bib_database(bib_path: Path = BIB_PATH) -> Dict[str, Dict[str, str]]:
    raw = bib_path.read_text(encoding="utf-8")
    db: Dict[str, Dict[str, str]] = {}
    for m in re.finditer(r"@(\w+)\{([^,\s]+),(.*?)\n\}", raw, flags=re.DOTALL):
        key, body = m.group(2).strip(), m.group(3)
        fields: Dict[str, str] = {}
        for fm in re.finditer(
            r"(\w+)\s*=\s*\{((?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*)\}", body
        ):
            fields[fm.group(1).lower()] = _clean_latex(fm.group(2))
        db[key] = fields
    return db


def format_authors_vancouver(author_str: str, max_authors: int = 6) -> str:
    parts = [a.strip() for a in author_str.split(" and ") if a.strip()]
    formatted = []
    for p in parts:
        if "," in p:
            last, given = [x.strip() for x in p.split(",", 1)]
            initials = "".join(
                w[0].upper() for w in re.split(r"[\s\-]+", given) if w and w[0].isalpha()
            )
            formatted.append(f"{last} {initials}" if initials else last)
        else:
            formatted.append(p)
    if len(formatted) > max_authors:
        return ", ".join(formatted[:max_authors]) + ", et al."
    return ", ".join(formatted)


def format_reference_line(num: int, fields: Dict[str, str]) -> str:
    authors = format_authors_vancouver(fields.get("author", "")).rstrip(".")
    title = fields.get("title", "").rstrip(".")
    journal = fields.get("journal", "")
    year = fields.get("year", "")
    vol = fields.get("volume", "")
    issue = fields.get("number", "")
    pages = fields.get("pages", "")
    doi = fields.get("doi", "")
    is_preprint = "preprint" in fields.get("note", "").lower() or journal.lower() == "biorxiv"

    loc = f"*{journal}*. {year}"
    if vol:
        loc += f";{vol}"
        if issue:
            loc += f"({issue})"
    if pages:
        loc += f":{pages}"
    loc += "."
    if is_preprint and "[Preprint]" not in loc:
        loc += " [Preprint]."
    doi_str = f" https://doi.org/{doi}" if doi else ""
    return f"{num}. {authors}. {title}. {loc}{doi_str}"


def render_numbered_citations(md_text: str, bib_db: Dict[str, Dict[str, str]]) -> str:
    """Replace [@key1; @key2] with sequential [1, 2] in order of first appearance and append ## References."""
    body = re.split(r"(?m)^##\s+References\b", md_text)[0].rstrip()
    key_to_num: Dict[str, int] = {}
    ordered_keys: List[str] = []

    def _replace_block(match: re.Match) -> str:
        inner = match.group(1)
        keys = re.findall(r"@([a-zA-Z0-9_:-]+)", inner)
        nums = []
        for k in keys:
            if k not in bib_db:
                raise KeyError(f"Unknown BibTeX key during rendering: {k}")
            if k not in key_to_num:
                key_to_num[k] = len(ordered_keys) + 1
                ordered_keys.append(k)
            nums.append(key_to_num[k])
        nums_sorted = sorted(set(nums))
        # Compress consecutive ranges of >=3 (e.g., 1, 2, 3 -> 1–3)
        ranges = []
        i = 0
        while i < len(nums_sorted):
            j = i
            while j + 1 < len(nums_sorted) and nums_sorted[j + 1] == nums_sorted[j] + 1:
                j += 1
            if j - i >= 2:
                ranges.append(f"{nums_sorted[i]}–{nums_sorted[j]}")
            elif j - i == 1:
                ranges.append(f"{nums_sorted[i]}, {nums_sorted[j]}")
            else:
                ranges.append(str(nums_sorted[i]))
            i = j + 1
        return f"[{', '.join(ranges)}]"

    rendered_body = re.sub(r"\[(@[^\]]+)\]", _replace_block, body)

    # Ensure any remaining verified BibTeX entry (if any) is appended deterministically
    for k in bib_db:
        if k not in key_to_num:
            key_to_num[k] = len(ordered_keys) + 1
            ordered_keys.append(k)

    ref_lines = [format_reference_line(idx + 1, bib_db[k]) for idx, k in enumerate(ordered_keys)]
    return f"{rendered_body}\n\n---\n\n## References\n\n" + "\n".join(ref_lines) + "\n"


def renumber_tables_results_first(text: str) -> str:
    """When Methods moves after Discussion (mSystems & GigaScience), renumber Tables 1..5 sequentially."""
    mapping = {
        "Table 1": "__TBL_5__",
        "Table 2": "__TBL_1__",
        "Table 3": "__TBL_2__",
        "Table 4": "__TBL_3__",
        "Table 5": "__TBL_4__",
    }
    out = text
    for src, placeholder in mapping.items():
        out = re.sub(rf"\b{src}\b", placeholder, out)
    for idx in range(1, 6):
        out = out.replace(f"__TBL_{idx}__", f"Table {idx}")
    return out


def fix_sub_figure_paths(text: str) -> str:
    return text.replace("](../results/figures/", "](../../../results/figures/")


def extract_master_parts(master_text: str) -> Dict[str, str]:
    title = master_text.splitlines()[0].strip()
    pre_abs = re.split(r"(?m)^##\s+Abstract\b", master_text)[0]
    author_lines = [ln for ln in pre_abs.splitlines()[1:] if ln.strip()]
    author_block = "\n".join(author_lines).strip()

    def _sec(header_regex: str) -> str:
        m = re.search(rf"(?ms)^{header_regex}\s*\n(.*?)(?=^##\s+|\Z)", master_text)
        if not m:
            raise ValueError(f"Could not locate section matching: {header_regex}")
        content = re.sub(r"(?m)^---\s*$", "", m.group(1)).strip()
        return content

    abs_full = _sec(r"##\s+Abstract")
    kw_match = re.search(r"(\*\*Keywords:\*\*.*)", abs_full)
    keywords_line = kw_match.group(1).strip() if kw_match else ""
    abs_structured = re.sub(r"\*\*Keywords:\*\*.*", "", abs_full).strip()

    return {
        "title": title,
        "author_block": author_block,
        "abstract_structured": abs_structured,
        "keywords": keywords_line,
        "importance": _sec(r"##\s+Importance"),
        "intro": _sec(r"##\s+1\.\s+Introduction"),
        "methods": _sec(r"##\s+2\.\s+Methods"),
        "results": _sec(r"##\s+3\.\s+Results"),
        "discussion": _sec(r"##\s+4\.\s+Discussion"),
        "conclusions": _sec(r"##\s+5\.\s+Conclusions"),
        "data_avail": _sec(r"##\s+Data and Code Availability"),
        "declarations": _sec(r"##\s+Declarations"),
    }


def _strip_section_numbers(sec_text: str) -> str:
    """Convert `### 2.1 Heading` -> `### Heading` for journals using unnumbered subheadings."""
    return re.sub(r"(?m)^###\s+\d+\.\d+\s+", "### ", sec_text)


def count_words(s: str) -> int:
    return len(re.findall(r"\b[A-Za-z0-9'-]+\b", s))


def build_msystems_package(parts: Dict[str, str], bib_db: Dict[str, Dict[str, str]]) -> Tuple[str, str]:
    """ASM mSystems: Unstructured Abstract <=250w, Importance <=150w, Results/Discussion before Materials and Methods."""
    # Concise unstructured single-paragraph Abstract (~235 words <= 250 cap)
    abs_msystems = (
        "Public 16S rRNA archives underpin microbiome biomarker discovery, yet generic calls for metadata "
        "harmonization and multi-method testing lack an end-to-end priority ranking. Auditing 8,783 unique public "
        "16S BioSamples (407 BioProjects) and 400 native BioSample XMLs revealed 56.77% sample-level (57.91% "
        "BioProject-weighted) MIxS-12 compliance; among human XMLs, 1.0% populated canonical `host_disease` (2.17% "
        "study-weighted), 27.0% buried labels in custom keys or titles, and 72.0% omitted clinical status. Propagating "
        "unadjusted (`M0`), demographic (`M1`), and confounder-adjusted (`M2`, categorical collection year) metadata "
        "across 48 pipelines, 288 PERMANOVA models with `betadisper` checks, and 1,440 multivariable differential "
        "abundance specifications across two mechanistic boundary gut cohorts exposed a two-layer batch in autism "
        "cohort `PRJNA642975` despite complete demographics and uniform published wet-lab protocols: an undocumented "
        "read-length split (82.2% of cases at 184–190 bp versus 100.0% of controls at 250 bp) plus a 2018-versus-2019 "
        "wave. Full `M2` adjustment and 250 bp restriction (n = 49; homogeneous `betadisper` $p = 0.824$) both "
        "abolished *Bacteroides* depletion (96.7% to 0.0%) and reversed *Akkermansia* to depletion; year-matched "
        "2019-only contrasts (n = 16) confirmed 24.08%–37.39% variance from read length alone. Descriptive orthogonal "
        "decomposition across three balanced blocks established context-dependent regime inversion: DAA choice led "
        "uniform `PRJEB34168` (33.99%; 34.86% rank), whereas metadata curation dominated `PRJNA642975` (43.72%; "
        "43.41% rank), with QIIME 2 versioning at 0.00%, motivating our four-stage curation and 8–16-specification "
        "minimal multiverse protocol."
    )

    # Importance box (~138 words <= 150 cap)
    imp_msystems = (
        "Public sequencing archives hold hundreds of thousands of microbiome datasets, yet clinical associations often "
        "fail to replicate. Rather than reiterating that batch effects and analytical choices matter, integrating a "
        "repository-scale XML audit with a 1,440-specification benchmark across two mechanistic boundary cohorts "
        "establishes a quantitative priority ranking and context-dependent regime inversion. Even under complete "
        "demographics and uniform published wet-lab protocols, an unrecorded FASTQ read-length and primer-trimming "
        "split compounded by a collection-year wave accounted for over two-fifths of downstream variance, severely "
        "inflating apparent community-wide dysbiosis, doubling dispersion, and inverting genus associations that "
        "text-based harmonizers cannot detect. Conversely, when sequencing geometry was uniform, estimator choice and "
        "categorical temporal control led inference while software upgrades contributed zero variance. Our executable "
        "four-stage curation, sequence-forensics, and 8–16-specification minimal multiverse protocol translates these "
        "thresholds into routine clinical practice."
    )

    disc_combined = _strip_section_numbers(parts["discussion"]) + "\n\n" + parts["conclusions"]

    ack_and_ai = (
        "## Acknowledgments\n\n"
        "This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors. "
        "The authors declare that they have no competing interests.\n\n"
        "**Author Contributions (CRediT):** S.K. (Sora Kato): Conceptualization, Methodology, Software, Validation, Formal analysis, "
        "Investigation, Data curation, Writing – original draft, Writing – review and editing, Visualization, Project administration. "
        "S.N. (Shoji Nishimura): Conceptualization, Supervision, Project administration, Writing – review and editing. "
        "All authors read and approved the final manuscript.\n\n"
        "**Generative AI and AI-Assisted Technologies Disclosure (ASM Policy):** During the preparation of this study, "
        "the authors used the Google Antigravity agentic development environment powered by Google Gemini models "
        "(accessed November–December 2026) for pipeline script engineering, automated unit-test construction, and English prose "
        "refinement across manuscript sections. All raw data retrievals, bioinformatic and statistical executions, "
        "numerical results, figures, and bibliographic records were independently verified by the authors, who take "
        "full responsibility for the content of the manuscript."
    )

    raw_doc = (
        f"{parts['title']}\n\n"
        f"{parts['author_block']}\n\n"
        f"## Abstract\n\n{abs_msystems}\n\n{parts['keywords']}\n\n---\n\n"
        f"## Importance\n\n{imp_msystems}\n\n---\n\n"
        f"## Introduction\n\n{parts['intro']}\n\n---\n\n"
        f"## Results\n\n{_strip_section_numbers(parts['results'])}\n\n---\n\n"
        f"## Discussion\n\n{disc_combined}\n\n---\n\n"
        f"## Materials and Methods\n\n{_strip_section_numbers(parts['methods'])}\n\n---\n\n"
        f"## Data Availability\n\n{parts['data_avail']}\n\n---\n\n"
        f"{ack_and_ai}\n"
    )
    doc = fix_sub_figure_paths(renumber_tables_results_first(raw_doc))
    doc = render_numbered_citations(doc, bib_db)

    cover = (
        "# Cover Letter — Submission to *mSystems* (American Society for Microbiology)\n\n"
        "Dear Editor-in-Chief and Editorial Board of *mSystems*,\n\n"
        "Please find enclosed our Research Article manuscript entitled **\"Hidden Sequence-Level Batches and Analytical "
        "Multiverse Variability Jointly Govern Reproducibility in Public 16S rRNA Microbiome Studies: A Repository Audit "
        "and 1,440-Specification Benchmark\"** for consideration for publication in *mSystems*.\n\n"
        "### Scientific Significance and Fit With *mSystems*\n"
        "Secondary reuse of public 16S rRNA archives is central to systems microbiology, yet non-replication is widespread. "
        "Prior benchmarks have examined repository metadata quality or differential abundance tools separately. Here, we "
        "connect a repository-scale audit of 8,783 unique BioSamples (paired with direct parsing of 400 native BioSample "
        "XML documents) to an exhaustive 1,440-specification end-to-end multiverse benchmark across two contrasting clinical "
        "gut cohorts (`PRJEB34168` and `PRJNA642975`):\n"
        "1. **Native XML vs. API Indexing Audit (Sample & BioProject Levels):** Direct XML parsing shows that canonical "
        "MIxS `host_disease` tags appear in only 1.0% of human records (2.17% BioProject-weighted across 92 studies), "
        "while 27.0% bury labels in non-standard tags/titles and 72.0% omit them entirely.\n"
        "2. **Forensic FASTQ & Compound Temporal Batch Disentanglement:** Raw read profiling uncovered an undocumented "
        "184–190 bp versus 250 bp primer/read-length split in 82.2% of autism cases in `PRJNA642975`, compounded by a "
        "2018-versus-2019 collection wave. Full `M2` adjustment and homogeneous `250 bp`-only restriction (n = 49; "
        "homogeneous `betadisper` $p = 0.824$) both abolished reported *Bacteroides* depletion (96.7% to 0.0%) and "
        "reversed *Akkermansia* to depletion, while year-matched 2019-only ASD contrasts (n = 16) confirmed 24.08%–37.39% "
        "community variance and -2.96 $\\log_2\\text{FC}$ *Bacteroides* depletion from read length alone.\n"
        "3. **Regime Inversion & Four-Stage Minimal Multiverse Protocol (Native $\\log_2\\text{FC}$ & Rank-$\\eta^2$):** "
        "Replacing singular two-level REML models with three strictly balanced orthogonal factorial blocks covering all "
        "24 pipelines establishes context-dependent regime inversion: DAA estimator choice leads variance in uniform "
        "`PRJEB34168` (33.99%; 34.86% rank-$\\eta^2$; categorical temporal control 20.97%), whereas metadata and batch "
        "curation dominate `PRJNA642975` (43.72%; 43.41% rank-$\\eta^2$), and QIIME 2 upgrades (`2024.5` to `2026.10`) "
        "contribute 0.00%—operationalized into an executable four-stage curation and 8–16-specification minimal "
        "multiverse protocol (Box 1).\n\n"
        "### Open Science and ASM Generative AI Disclosure\n"
        "All primary tables, 1,440 multivariable DAA outputs, conda lockfiles, unit tests, and Colab notebooks are openly "
        "available via GitHub (`https://github.com/hakubishin014/microbiome-multiverse-audit`) and Zenodo "
        "(`https://doi.org/10.5281/zenodo.25087010`; `REPRODUCIBILITY.md`, `CHECKSUMS.sha256`). In accordance with ASM policy, we "
        "disclose in the Acknowledgments and here that the Google Antigravity environment powered by Google Gemini models "
        "(November–December 2026) assisted with pipeline engineering, unit-test automation, and English prose polishing; all data, "
        "code, statistical outputs, and references were independently verified by the authors.\n\n"
        "This manuscript is original, is not under consideration elsewhere, and has been approved by all authors.\n\n"
        "Sincerely,\n\n"
        "Shoji Nishimura (Corresponding Author, on behalf of Sora Kato and Shoji Nishimura)\n"
        "Faculty of Human Sciences, Waseda University, 2-579-15 Mikajima, Tokorozawa, Saitama 359-1192, Japan\n"
        "ORCID: https://orcid.org/0000-0001-5975-2002 | Email: kickaha@waseda.jp\n"
    )
    return doc, cover


def build_microbiome_package(parts: Dict[str, str], bib_db: Dict[str, Dict[str, str]]) -> Tuple[str, str]:
    """BMC Microbiome: Structured Abstract (Background/Results/Conclusions <=350w), no Importance, BMC Declarations."""
    # Update Abstract wording to replace 'fabricated' if present (already clean in master, verify)
    abs_bmc = parts["abstract_structured"].replace(
        "fabricated community-wide dysbiosis",
        "severely inflated apparent community-wide dysbiosis",
    )

    bmc_declarations = (
        "## Declarations\n\n"
        "### Ethics approval and consent to participate\n"
        "Not applicable. All analyses were performed on publicly archived, de-identified sequencing reads and metadata "
        "hosted by the European Nucleotide Archive (ENA) and NCBI BioSample.\n\n"
        "### Consent for publication\n"
        "Not applicable.\n\n"
        "### Availability of data and materials\n"
        f"{parts['data_avail']}\n\n"
        "### Competing interests\n"
        "The authors declare that they have no competing interests.\n\n"
        "### Funding\n"
        "This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.\n\n"
        "### Authors' contributions\n"
        "S.K. (Sora Kato): Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, "
        "Data curation, Writing – original draft, Writing – review and editing, Visualization, Project administration. "
        "S.N. (Shoji Nishimura): Conceptualization, Supervision, Project administration, Writing – review and editing. "
        "All authors read and approved the final manuscript.\n\n"
        "### Acknowledgments and Generative AI Disclosure\n"
        "In accordance with Springer Nature and BMC editorial policies, the authors disclose that the Google Antigravity "
        "agentic development environment powered by Google Gemini models (accessed November–December 2026) was used to assist with "
        "pipeline script implementation, automated unit-test construction, and English language editing. All datasets, "
        "statistical models, figures, and bibliographic DOI citations were independently verified by the authors, who take "
        "full responsibility for the manuscript.\n"
    )

    raw_doc = (
        f"{parts['title']}\n\n"
        f"{parts['author_block']}\n\n"
        f"## Abstract\n\n{abs_bmc}\n\n{parts['keywords']}\n\n---\n\n"
        f"## Background\n\n{parts['intro']}\n\n---\n\n"
        f"## Methods\n\n{_strip_section_numbers(parts['methods'])}\n\n---\n\n"
        f"## Results\n\n{_strip_section_numbers(parts['results'])}\n\n---\n\n"
        f"## Discussion\n\n{_strip_section_numbers(parts['discussion'])}\n\n---\n\n"
        f"## Conclusions\n\n{parts['conclusions']}\n\n---\n\n"
        f"{bmc_declarations}"
    )
    doc = fix_sub_figure_paths(raw_doc)
    doc = render_numbered_citations(doc, bib_db)

    cover = (
        "# Cover Letter — Submission to *Microbiome* (BMC / Springer Nature)\n\n"
        "Dear Editors-in-Chief of *Microbiome*,\n\n"
        "We are pleased to submit our Research Article entitled **\"Hidden Sequence-Level Batches and Analytical Multiverse "
        "Variability Jointly Govern Reproducibility in Public 16S rRNA Microbiome Studies: A Repository Audit and "
        "1,440-Specification Benchmark\"** for consideration in *Microbiome*.\n\n"
        "### Core Advances for the *Microbiome* Readership\n"
        "*Microbiome* has led community standards in differential abundance benchmarking and experimental rigor. Our "
        "study bridges two previously disconnected pillars of microbiome reproducibility—public BioSample curation and "
        "end-to-end analytical multiverse modeling:\n"
        "- **Repository & Native XML Audit (8,783 BioSamples + 400 Native XMLs):** Demonstrates that canonical MIxS "
        "`host_disease` tags are populated in just 1.0% of human BioSample XMLs (2.17% BioProject-weighted), separating "
        "non-standard tag burial (27.0%) from complete clinical omission (72.0%).\n"
        "- **Two-Layer Batch Forensics, PERMDISP & Sub-Cohort Disentanglement:** Identifies an undocumented read-length "
        "split in 82.2% of ASD samples in `PRJNA642975` compounded by a 2018-versus-2019 wave that severely inflated "
        "apparent community dysbiosis (`19.50%` Aitchison $R^2$) and doubled dispersion (`betadisper` $F = 384.17$). Both "
        "full-rank `M2` adjustment and dispersion-clean `250 bp`-only restriction (n = 49; `betadisper` $p = 0.824$) "
        "extinguished reported *Bacteroides* depletion (96.7% to 0.0%) and confirmed *Akkermansia* depletion, while "
        "2019-only (n = 16) and short-only (n = 37) contrasts separated pure read-length (`24.08%–37.39%`) from pure "
        "collection-year (`16.05%–16.96%`) variance.\n"
        "- **Regime Inversion & Four-Stage Minimal Multiverse Protocol (Native $\\log_2\\text{FC}$ & Rank-$\\eta^2$):** "
        "Establishes context-dependent regime inversion in which multivariable DAA estimator choice (`ALDEx2`, `ANCOM-BC2`, "
        "`DESeq2`, `LinDA`, `MaAsLin2`) leads uniform `PRJEB34168` (33.99%; 34.86% rank-$\\eta^2$; categorical year "
        "curation 20.97%) whereas metadata/batch curation dominates `PRJNA642975` (43.72%; 43.41% rank-$\\eta^2$), with "
        "`QIIME 2` versioning at 0.00%—translated directly into an actionable four-stage curation and 8–16-specification "
        "minimal multiverse protocol (Box 1).\n\n"
        "### Declarations and Springer Nature AI Transparency\n"
        "All data, locked environments, unit-tested scripts, and SHA256 checksums are openly archived on GitHub "
        "(`https://github.com/hakubishin014/microbiome-multiverse-audit`) and Zenodo (`https://doi.org/10.5281/zenodo.25087010`) "
        "for full reproducibility. As disclosed in the Declarations section, Google Antigravity (powered by Google Gemini models, "
        "November–December 2026) assisted with script engineering, unit testing, and English language editing under full human "
        "verification. This manuscript is original and is not under review elsewhere.\n\n"
        "Sincerely,\n\n"
        "Shoji Nishimura (Corresponding Author, on behalf of Sora Kato and Shoji Nishimura)\n"
        "Faculty of Human Sciences, Waseda University, 2-579-15 Mikajima, Tokorozawa, Saitama 359-1192, Japan\n"
        "ORCID: https://orcid.org/0000-0001-5975-2002 | Email: kickaha@waseda.jp\n"
    )
    return doc, cover


def build_gigascience_package(parts: Dict[str, str], bib_db: Dict[str, Dict[str, str]]) -> Tuple[str, str]:
    """OUP GigaScience: Official main.tex template structure (Background/Results/Conclusions <=250w, Data Description, OUP sections, 3-point AI disclosure)."""
    # Official main.tex line 53: Background / Results / Conclusions (<= 250 words, minimal abbreviations, zero citations)
    abs_giga = (
        "**Background:** Reusing public 16S rRNA datasets underpins microbiome biomarker discovery, yet generic calls "
        "for metadata harmonization and multi-method testing lack an end-to-end priority ranking.\n\n"
        "**Results:** Auditing 8,783 unique public 16S BioSamples (407 BioProjects) and 400 native BioSample XMLs "
        "revealed 56.77% sample-level (57.91% BioProject-weighted) Minimum Information about any (x) Sequence "
        "compliance; among human XMLs, 1.0% used canonical `host_disease` (2.17% study-weighted), 27.0% buried labels "
        "in custom keys or titles, and 72.0% omitted clinical status. Propagating three harmonized metadata states "
        "(categorical collection year) across 48 pipelines, 288 multivariate variance models with dispersion checks, "
        "and 1,440 multivariable differential abundance specifications across two mechanistic boundary gut cohorts "
        "exposed a two-layer batch in autism cohort `PRJNA642975` despite complete demographics and uniform published "
        "wet-lab protocols: an undocumented read-length split (82.2% of cases at 184–190 bp versus 100.0% of controls "
        "at 250 bp) plus a 2018-versus-2019 wave. Full adjustment and 250 bp restriction (n = 49; homogeneous "
        "dispersion) both abolished *Bacteroides* depletion (96.7% to 0.0%) and reversed *Akkermansia* to depletion; "
        "year-matched 2019-only contrasts (n = 16) confirmed 24.08%–37.39% variance from read length alone. Descriptive "
        "orthogonal decomposition across three balanced blocks established context-dependent regime inversion: estimator "
        "choice led uniform `PRJEB34168` (33.99%; 34.86% rank) whereas metadata curation dominated `PRJNA642975` "
        "(43.72%; 43.41% rank), with QIIME 2 versioning at 0.00%.\n\n"
        "**Conclusions:** Our actionable four-stage curation, sequence-forensics, and 8–16-specification minimal "
        "multiverse protocol translates these thresholds into reproducible clinical practice."
    )

    data_desc_sec = (
        "## Data Description\n\n"
        "This study integrates two complementary public microbiome data resources curated for full local and cloud "
        "reproducibility. At Tier 1, we assembled a deduplicated repository-wide metadata benchmark comprising 8,783 "
        "unique Illumina 16S rRNA amplicon BioSamples across 407 BioProjects retrieved from the European Nucleotide "
        "Archive (ENA) across human gut (n = 4,500), human non-gut (n = 1,486), soil (n = 1,484), and aquatic (n = 1,313) "
        "habitats, paired with BioProject-weighted sensitivity metrics and a deterministic stratified sample of 400 "
        "native BioSample XML documents retrieved directly from the EBI/ENA Browser XML API. At Tier 2, we curated "
        "MD5-verified paired-end Illumina V4 (`515F–806R`) raw FASTQ reads (302 files; 1.365 GB), three harmonized "
        "sample-metadata matrices (`M0`, `M1`, `M2`), 48 primary pipeline count and taxonomy tables, 1,440 multivariable "
        "differential abundance outputs, 720 community PERMANOVA models, and 336 PERMDISP (`betadisper`) evaluations "
        "across two published clinical case-control cohorts: relapsing-remitting multiple sclerosis (`PRJEB34168` / "
        "`ERP117035`, n = 65) [@choileain2020cxcr3] and pediatric autism spectrum disorder (`PRJNA642975` / `SRP269299`, "
        "n = 86) [@cao2021dysbiotic]. All derived datasets, environment lockfiles, and SHA256 checksums are openly "
        "archived for reuse in benchmarking metadata harmonizers and differential abundance workflows."
    )

    oup_ai_statement = (
        "In compliance with Oxford University Press (OUP) and *GigaScience* policies on Generative AI and AI-Assisted "
        "Technologies, the authors provide the following three-point disclosure: "
        "(1) **Model and Tool Identification:** The authors utilized the Google Antigravity agentic integrated development "
        "environment powered by Google Gemini large language models during November–December 2026. "
        "(2) **Scope and Sections of Use:** Assistance was restricted to Python, R, and LaTeX pipeline script implementation "
        "(`Methods` / supporting source code), automated unit-test suite generation, and English prose polishing and "
        "structural formatting across manuscript sections. No synthetic data, statistical outputs, or unverified "
        "references were generated by AI. "
        "(3) **Human Verification and Accountability:** Every public dataset download, MD5/SHA256 checksum, bioinformatic "
        "and statistical execution, numerical value, figure, and Crossref/EuropePMC bibliographic DOI record was "
        "independently audited and verified by the human authors, who assume full responsibility for the integrity, "
        "accuracy, and originality of the manuscript."
    )

    source_code_sec = (
        "## Availability of source code and requirements\n\n"
        "- **Project name:** Microbiome Metadata Audit and 1,440-Specification Multiverse Benchmark\n"
        "- **Project home page:** `https://github.com/hakubishin014/microbiome-multiverse-audit`\n"
        "- **Archived version (Zenodo DOI):** `https://doi.org/10.5281/zenodo.25087010`\n"
        "- **Operating system(s):** macOS (`arm64` / `x86_64` via Rosetta 2) and Linux (including Google Colaboratory)\n"
        "- **Programming language:** Python (`v3.9`–`v3.12`), R (`v4.4`), and POSIX Bash\n"
        "- **Other requirements:** `micromamba` / `conda` with locked environment manifests (`QIIME 2 2026.10`, "
        "`QIIME 2 2024.5`, `ALDEx2 v1.38.0`, `ANCOMBC v2.8.0`, `DESeq2 v1.46.0`, `vegan v2.7-5`, `lme4 v2.0-6`)\n"
        "- **License:** MIT License\n"
        "- **Any restrictions to use by non-academics:** None"
    )

    oup_declarations = (
        "## Declarations\n\n"
        "### List of abbreviations\n"
        "ALDEx2: ANOVA-Like Differential Expression tool version 2; ANCOM-BC2: Analysis of Compositions of Microbiomes "
        "with Bias Correction 2; ASD: autism spectrum disorder; ASV: amplicon sequence "
        "variant; BH-FDR: Benjamini–Hochberg false discovery rate; BMI: body mass index; CLR: centered log-ratio; "
        "DAA: differential abundance analysis; ENA: European Nucleotide Archive; FAIR: "
        "Findable, Accessible, Interoperable, and Reusable; FWL: Frisch–Waugh–Lovell; GTDB: Genome Taxonomy Database; "
        "LFC: log2 fold change; LLM: large language model; MIxS: Minimum Information about any (x) Sequence; NT: "
        "neurotypical; OTU: operational taxonomic unit; OUP: Oxford University Press; "
        "PERMANOVA: permutational multivariate analysis of variance; PERMDISP: permutational analysis of multivariate "
        "dispersions; QC: quality control; REML: restricted maximum "
        "likelihood; RRMS: relapsing-remitting multiple sclerosis; RSS: resident set size; sOTU: sub-operational "
        "taxonomic unit; SRA: Sequence Read Archive; TSS: total-sum scaling; "
        "VIF: variance inflation factor.\n\n"
        "### Ethical Approval\n"
        "Not applicable. This study reanalyzed publicly archived, de-identified sequencing data and sample metadata.\n\n"
        "### Consent for publication\n"
        "Not applicable.\n\n"
        "### Competing Interests\n"
        "The authors declare that they have no competing interests.\n\n"
        "### Funding\n"
        "This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.\n\n"
        "### Author's Contributions\n"
        "S.K. (Sora Kato): Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, "
        "Data curation, Writing – original draft, Writing – review and editing, Visualization, Project administration. "
        "S.N. (Shoji Nishimura): Conceptualization, Supervision, Project administration, Writing – review and editing. "
        "All authors read and approved the final manuscript.\n\n"
        "### Declaration of Generative AI and AI-Assisted Technologies\n"
        f"{oup_ai_statement}\n\n"
        "## Acknowledgements\n\n"
        "Not applicable."
    )

    raw_doc = (
        f"{parts['title']}\n\n"
        f"{parts['author_block']}\n\n"
        f"## Abstract\n\n{abs_giga}\n\n{parts['keywords']}\n\n---\n\n"
        f"## Background\n\n{parts['intro']}\n\n---\n\n"
        f"{data_desc_sec}\n\n---\n\n"
        f"## Analyses\n\n{_strip_section_numbers(parts['results'])}\n\n---\n\n"
        f"## Discussion\n\n{_strip_section_numbers(parts['discussion'])}\n\n---\n\n"
        f"## Potential implications\n\n{parts['conclusions']}\n\n---\n\n"
        f"## Methods\n\n{_strip_section_numbers(parts['methods'])}\n\n---\n\n"
        f"{source_code_sec}\n\n---\n\n"
        f"## Data availability\n\n{parts['data_avail']}\n\n---\n\n"
        f"{oup_declarations}\n"
    )
    doc = fix_sub_figure_paths(renumber_tables_results_first(raw_doc))
    doc = render_numbered_citations(doc, bib_db)

    cover = (
        "# Cover Letter — Submission to *GigaScience* (Oxford University Press)\n\n"
        "Dear Editor-in-Chief and Editorial Team of *GigaScience*,\n\n"
        "We are delighted to submit our Research manuscript entitled **\"Hidden Sequence-Level Batches and Analytical "
        "Multiverse Variability Jointly Govern Reproducibility in Public 16S rRNA Microbiome Studies: A Repository Audit "
        "and 1,440-Specification Benchmark\"** for consideration for publication in *GigaScience*.\n\n"
        "### Alignment With *GigaScience* Standards in FAIR Data Reuse and Computational Reproducibility\n"
        "*GigaScience* has set the benchmark for FAIR omics metadata auditing (including recent studies on BioSample LLM "
        "standardization and FAIR stations) and transparent workflow benchmarking. Our manuscript advances this mission by "
        "connecting repository-scale metadata/XML forensics directly to a 1,440-specification end-to-end bioinformatic and "
        "statistical multiverse executed within strict, consumer-accessible 14 GB hardware guardrails (observed peak RSS "
        "`5.98 GiB` across 106 logged QIIME 2 steps):\n"
        "1. **Dual-Layer ENA + Native BioSample XML Audit (`n = 8,783` + `n = 400` XMLs):** Quantifies both sample-level "
        "and BioProject-weighted MIxS-12 shortfalls (56.77% / 57.91% valid) and native XML schema fragmentation (1.0% "
        "sample-level / 2.17% study-weighted canonical `host_disease`, 27.0% custom tag/title burial, 72.0% omission).\n"
        "2. **Two-Layer Batch Forensics, PERMDISP & Sub-Cohort Disentanglement:** Reveals an unrecorded 184–190 bp "
        "versus 250 bp primer-trimming split in `PRJNA642975` (`82.2%` of ASD cases vs. `0.0%` of controls) compounded "
        "by a 2018-versus-2019 collection wave that severely inflated apparent dysbiosis (`19.50%` Aitchison $R^2$) and "
        "doubled dispersion (`betadisper` $F = 384.17$)—disentangled via dispersion-clean `250 bp`-only (`n = 49`), "
        "year-matched 2019-only (`n = 16`, `24.08%–37.39%` $R^2$), and short-only year (`n = 37`, `16.05%–16.96%` $R^2$) contrasts.\n"
        "3. **Regime Inversion & Four-Stage Minimal Multiverse Protocol (Native $\\log_2\\text{FC}$ & Rank-$\\eta^2$):** "
        "Demonstrates context-dependent regime inversion between statistical estimator variance (`33.99%` native / `34.86%` "
        "rank-$\\eta^2$ in uniform `PRJEB34168`, categorical temporal curation `20.97%`) and compound metadata/batch "
        "variance (`43.72%` / `43.41%` in `PRJNA642975`), with `QIIME 2` versioning at `0.00%` and a `+0.145`–`+0.149` "
        "Jaccard gain from harmonizing `Greengenes2` clade suffixes, distilled into an immediately executable four-stage "
        "curation and 8–16-specification minimal multiverse protocol (Box 1).\n\n"
        "### Mandatory Oxford University Press (OUP) Generative AI Disclosure (Identical to Manuscript Declarations)\n"
        f"{oup_ai_statement}\n\n"
        "*(Submission Portal Reminder: Ensure the corresponding Generative AI disclosure checkbox is also selected in the "
        "OUP ScholarOne / Editorial Manager submission interface.)*\n\n"
        "### Open Code, Data, and Reproducibility Package\n"
        "All source scripts, locked conda environments, 48 exported genus/ASV matrices, 1,440 DAA outputs, Colab notebooks, "
        "unit tests, and cryptographic SHA256 checksums (`CHECKSUMS.sha256`) are openly available on GitHub "
        "(`https://github.com/hakubishin014/microbiome-multiverse-audit`) and permanently archived on Zenodo "
        "(`https://doi.org/10.5281/zenodo.25087010`) for GigaDB cross-linking. This work is original and is not under consideration elsewhere.\n\n"
        "Sincerely,\n\n"
        "Shoji Nishimura (Corresponding Author, on behalf of Sora Kato and Shoji Nishimura)\n"
        "Faculty of Human Sciences, Waseda University, 2-579-15 Mikajima, Tokorozawa, Saitama 359-1192, Japan\n"
        "ORCID: https://orcid.org/0000-0001-5975-2002 | Email: kickaha@waseda.jp\n"
    )
    return doc, cover


def write_diff_guide(stats: Dict[str, Dict[str, int]]) -> None:
    content = f"""# Three-Journal Submission Differential Guide (`SUBMISSION_DIFF_GUIDE.md`)

All three submission-ready packages in `manuscript/submissions/` are generated deterministically from the canonical master manuscript (`manuscript/unified_manuscript.md`) and DOI-verified BibTeX database (`docs/references.bib`, 36 entries) via `scripts/10_build_journal_variants.py`.

---

## 1. Side-by-Side Journal Comparison Matrix

| Dimension | ***mSystems* (ASM)** | ***Microbiome* (BMC)** | ***GigaScience* (OUP)** |
| --- | --- | --- | --- |
| **Submission Directory** | `manuscript/submissions/msystems_asm/` | `manuscript/submissions/microbiome_bmc/` | `manuscript/submissions/gigascience_oup/` |
| **Manuscript File** | `manuscript_msystems.md` ({stats['msystems']['total']} words) | `manuscript_microbiome.md` ({stats['microbiome']['total']} words) | `manuscript_gigascience.md` ({stats['gigascience']['total']} words) |
| **Cover Letter File** | `cover_letter_msystems.md` | `cover_letter_microbiome.md` | `cover_letter_gigascience.md` |
| **Abstract Structure** | **Unstructured** (single paragraph) | **Structured** (`Background` / `Results` / `Conclusions`) | **Structured** (`Background` / `Results` / `Conclusions`) |
| **Abstract Word Cap (Actual)** | $\\le 250$ words (**{stats['msystems']['abstract']} words**) | $\\le 350$ words (**{stats['microbiome']['abstract']} words**) | $\\le 250$ words (**{stats['gigascience']['abstract']} words**) |
| **`Importance` Box** | **Required**, $\\le 150$ words (**{stats['msystems']['importance']} words**) | **Omitted** (not used by BMC) | **Omitted** (not used by OUP) |
| **Main Section Order** | `Introduction` $\\rightarrow$ `Results` $\\rightarrow$ `Discussion` $\\rightarrow$ `Materials and Methods` | `Background` $\\rightarrow$ `Methods` $\\rightarrow$ `Results` $\\rightarrow$ `Discussion` $\\rightarrow$ `Conclusions` | `Background` $\\rightarrow$ `Data Description` $\\rightarrow$ `Analyses` $\\rightarrow$ `Discussion` $\\rightarrow$ `Potential implications` $\\rightarrow$ `Methods` |
| **Table & Box Numbering** | `Box 1` (Four-Stage Protocol) + sequential `Table 1`–`Table 5` (`Results` `1–4`, `Methods` `5`) | `Box 1` (Four-Stage Protocol) + sequential `Table 1`–`Table 5` (`Methods` `1`, `Results` `2–5`) | `Box 1` (Four-Stage Protocol) + sequential `Table 1`–`Table 5` (`Analyses` `1–4`, `Methods` `5`) |
| **Software Metadata Section** | Integrated in `Materials and Methods` + `Data Availability` | Integrated in `Methods` + `Declarations` | Dedicated `Availability of source code and requirements` |
| **Reference Style** | Numbered `[1]`–`[36]` in citation order with full DOIs | Numbered `[1]`–`[36]` in citation order with full DOIs | Numbered `[1]`–`[36]` in citation order with full DOIs |
| **GenAI Disclosure Policy** | ASM disclosure in `Acknowledgments` + Cover Letter | Springer Nature / BMC disclosure in `Declarations` + Cover Letter | **OUP 3-Point Disclosure** (tool/model + November–December 2026, exact sections/tasks, human audit) in **both** `Declarations` & Cover Letter + portal checkbox |

---

## 2. Final Pre-Upload Checklist (Before Uploading to bioRxiv or Journal Portal)

1. **Publish Clean GitHub Release & Reserved Zenodo Record:**
   - Push `release_staging/github_clean/` to `https://github.com/hakubishin014/microbiome-multiverse-audit` and upload `release_staging/zenodo_archive_v1.0.0.tar.gz` to the reserved Zenodo record (`https://doi.org/10.5281/zenodo.25087010`).
   - Both confirmed URLs are already synchronized across `manuscript/unified_manuscript.md`, all three journal variants, `main.tex`, `preprint.tex`, `README.md`, and `ZENODO_METADATA.json`.
2. **Verified Author Metadata & Affiliations:**
   - Populated across all editions: **Sora Kato** (`0009-0006-7824-3266`, Graduate School of Human Sciences, Waseda University; `S.K.`) and **Shoji Nishimura** (`0000-0001-5975-2002`, Faculty of Human Sciences, Waseda University, corresponding author `kickaha@waseda.jp`; `S.N.`).
3. **High-Resolution Vector Figures (`results/figures/fig1..fig6.pdf` / `.png`):**
   - Upload `fig1_tier1_metadata_audit.pdf` through `fig6_variance_partitioning.pdf` (vector Type-42 TrueType fonts embedded) or 300 DPI `.png` files according to the submission portal's figure uploader.
4. **Portal AI Disclosure Checkbox (Especially OUP *GigaScience*):**
   - When submitting to *GigaScience*, ensure the Generative AI declaration checkbox in the online submission system matches the verbatim 3-point statement already included in `manuscript_gigascience.md` and `cover_letter_gigascience.md`.
"""
    DIFF_GUIDE.write_text(content, encoding="utf-8")


def main() -> None:
    bib_db = parse_bib_database(BIB_PATH)
    master_text = MASTER_MD.read_text(encoding="utf-8")
    parts = extract_master_parts(master_text)

    ms_doc, ms_cl = build_msystems_package(parts, bib_db)
    mb_doc, mb_cl = build_microbiome_package(parts, bib_db)
    gs_doc, gs_cl = build_gigascience_package(parts, bib_db)

    outputs = [
        (SUB_DIR / "msystems_asm" / "manuscript_msystems.md", ms_doc),
        (SUB_DIR / "msystems_asm" / "cover_letter_msystems.md", ms_cl),
        (SUB_DIR / "microbiome_bmc" / "manuscript_microbiome.md", mb_doc),
        (SUB_DIR / "microbiome_bmc" / "cover_letter_microbiome.md", mb_cl),
        (SUB_DIR / "gigascience_oup" / "manuscript_gigascience.md", gs_doc),
        (SUB_DIR / "gigascience_oup" / "cover_letter_gigascience.md", gs_cl),
    ]
    for path, content in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")

    def _sec_words(doc: str, hdr: str) -> int:
        m = re.search(rf"(?ms)^##\s+{re.escape(hdr)}\s*\n(.*?)(?=^##\s+|\Z)", doc)
        if not m:
            return 0
        lines = [
            ln
            for ln in m.group(1).splitlines()
            if not ln.strip().lower().startswith(("**keywords", "---"))
        ]
        return count_words("\n".join(lines))

    stats = {
        "msystems": {
            "total": count_words(ms_doc),
            "abstract": _sec_words(ms_doc, "Abstract"),
            "importance": _sec_words(ms_doc, "Importance"),
        },
        "microbiome": {
            "total": count_words(mb_doc),
            "abstract": _sec_words(mb_doc, "Abstract"),
            "importance": 0,
        },
        "gigascience": {
            "total": count_words(gs_doc),
            "abstract": _sec_words(gs_doc, "Abstract"),
            "importance": 0,
        },
    }
    write_diff_guide(stats)
    print("[JOURNAL VARIANTS BUILT]")
    for k, v in stats.items():
        print(f"  {k:12s}: total={v['total']}w | abstract={v['abstract']}w | importance={v['importance']}w")


if __name__ == "__main__":
    main()
