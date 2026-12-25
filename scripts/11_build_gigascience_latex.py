#!/usr/bin/env python3
"""Build the official OUP GigaScience (`oup-contemporary.cls`) LaTeX package,
Overleaf ZIP (with lightweight preview figures + 1-line vector toggle), and a
neutral journal-agnostic Preprint (`preprint.tex`) edition for bioRxiv.

Strictly preserves official template support files (`oup-contemporary.cls`,
`vancouver-authoryear.bst`, `gigascience-logo.pdf`, `oup.pdf`) byte-for-byte
unmodified and preserves high-resolution 300 DPI PNGs in `results/figures/`.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import zipfile
from pathlib import Path
from typing import Dict, List, Tuple

PROJECT_ROOT = Path(os.environ.get("BIOINFO_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
MASTER_MD = PROJECT_ROOT / "manuscript" / "unified_manuscript.md"
BIB_SRC = PROJECT_ROOT / "docs" / "references.bib"
FIG_SRC_DIR = PROJECT_ROOT / "results" / "figures"
TPL_DIR = PROJECT_ROOT / "Template_for_GigaScience_Journal_Manuscript_Submissions"
PREVIEW_DIR = TPL_DIR / "figures_preview"
OUT_ZIP = (
    PROJECT_ROOT
    / "manuscript"
    / "submissions"
    / "gigascience_oup"
    / "GigaScience_Overleaf_Submission.zip"
)
PREPRINT_SUB_DIR = PROJECT_ROOT / "manuscript" / "submissions" / "preprint_biorxiv"

FIG_META: Dict[str, Tuple[str, str]] = {
    "fig1_tier1_metadata_audit": (
        "fig:tier1",
        "Tier 1 metadata quality audit across 8,783 public 16S rRNA BioSamples (407 BioProjects) and 400 native BioSample XML documents. (A) Standardized ENA \\texttt{read\\_run} compliance separating valid values, pseudo-missing placeholders, and absent/unindexed fields across 12 MIxS proxy attributes. (B) Direct native BioSample XML verification ($n = 400$; 100 per cohort) classifying clinical disease/status annotations into canonical MIxS XML tags, non-standard XML keys or sample titles, and truly absent/placeholder records. (C) Lexical Shannon entropy and variant counts across populated concepts. (D) Cohort-level mean MIxS-12 compliance and repository-wide consistency benchmarks.",
    ),
    "fig2_tier2_metadata_permanova_batch": (
        "fig:permanova",
        "Community-level beta-diversity sensitivity across 24 primary pipelines per cohort. (A) \\texttt{PRJEB34168} comparing harmonized full-cohort states (\\texttt{M0}, \\texttt{M1}, categorical-year \\texttt{M2}; $n = 65$) against complete-case BMI deletion (\\texttt{CC Unadj.} and categorical-year \\texttt{CC Adjusted}; $n = 52$). (B) \\texttt{PRJNA642975} showing persistence of inflated disease $R^2$ after demographic adjustment (\\texttt{M1}) and complete loss of statistical significance after jointly adjusting for the undocumented FASTQ batch and collection year (\\texttt{M2}). (C) Marginal PERMANOVA $R^2$ decomposition in \\texttt{PRJNA642975} \\texttt{M2}, comparing ASD status against FASTQ read-length batch, categorical collection year (2018 vs. 2019), host age, and host sex.",
    ),
    "fig3_collinearity_disentanglement": (
        "fig:collinearity",
        "Disentangling two-layer compound batch confounding in \\texttt{PRJNA642975} across 24 primary pipelines and five multivariable DAA estimators. (A) Marginal PERMANOVA $R^2$ comparing confounded full-cohort \\texttt{M0} ($n = 86$), batch- and year-free \\texttt{250 bp}-only ASD versus NT restriction ($n = 49$; homogeneous \\texttt{betadisper}), full \\texttt{M2} (+batch +categorical year, $n = 86$), year-matched 2019-only ASD read-length contrast (8 short vs. 8 long, $n = 16$), and read-length-matched short-only ASD collection-year contrast (29 in 2018 vs. 8 in 2019, $n = 37$). (B) Genus-level ASD median $\\log_2$ fold changes (10\\% prevalence threshold) comparing confounded \\texttt{M0}, homogeneous \\texttt{250 bp}-only restriction (\\texttt{age + sex} adjusted), and full \\texttt{M2}. (C) Year-controlled read-length batch shift inside ASD patients (10\\% prevalence threshold) comparing pure 2019-only restriction ($n = 16$) and year-plus-demographics-adjusted ASD models ($n = 45$).",
    ),
    "fig4_specification_curve_signflips": (
        "fig:speccurve",
        "Multiverse specification curves and significant directional sign-flip distributions across 720 multivariable specifications per cohort (\\texttt{ALDEx2}, \\texttt{ANCOM-BC2}, \\texttt{DESeq2}, \\texttt{LinDA}, \\texttt{MaAsLin2}). Top panels display ranked $\\log_2$ fold-change curves colored by BH-FDR significance and direction for representative contested genera (\\textit{Paraprevotella} in \\texttt{PRJEB34168}; \\textit{Acinetobacter} in \\texttt{PRJNA642975}). Bottom panels plot 5th--95th percentile effect-size intervals and significant positive/negative counts (\\texttt{+pos/-neg}) for the 14 most contested core genera per cohort.",
    ),
    "fig5_cross_axis_concordance_heatmaps": (
        "fig:concordance",
        "Cross-axis concordance across 1,440 multivariable specifications. Top panels show mean pairwise Spearman $\\rho$ (effect-size rank correlation) and non-empty Jaccard overlap ($q < 0.05$ genus sets) when varying one axis at a time while holding all other six axes constant. Bottom panels display $5 \\times 5$ pairwise Spearman $\\rho$ heatmaps across \\texttt{ALDEx2}, \\texttt{ANCOM-BC2}, \\texttt{DESeq2}, \\texttt{LinDA}, and \\texttt{MaAsLin2} on identical input tables and metadata models.",
    ),
    "fig6_variance_partitioning": (
        "fig:varpart",
        "Descriptive orthogonal sum-of-squares variance decomposition across core gut genera without normality or singular random-effects assumptions. (A) Block 1 balanced 6-axis core (1,080 specifications; all 15 two-way interactions plus $\\ge 3$-way residual) for native $\\log_2\\text{FC}$ (bars = $\\eta^2$; hollow diamonds = nonparametric rank-transformed $\\eta^2$). (B) Block 1 orthogonal decomposition for capped statistical evidence (\\texttt{-log10 p}; bars = $\\eta^2$; diamonds = rank-$\\eta^2$). (C) Strictly balanced matched-block extensions on native $\\log_2\\text{FC}$: Block 2 (720 specifications incorporating legacy \\texttt{Greengenes 13\\_8}) and Block 3 (360 specifications isolating \\texttt{QIIME 2 2026.10} versus \\texttt{2024.5}).",
    ),
}


def escape_code_span(code: str) -> str:
    """Convert inline backtick content to safe 7-bit ASCII pdflatex \\texttt{...} or \\url{...}."""
    if code.startswith(("http://", "https://")):
        return rf"\url{{{code}}}"
    s = code.replace("\\", r"\textbackslash{}")
    for ch, rep in [
        ("_", r"\_"),
        ("%", r"\%"),
        ("&", r"\&"),
        ("#", r"\#"),
        ("$", r"\$"),
        ("{", r"\{"),
        ("}", r"\}"),
        ("~", r"\textasciitilde{}"),
        ("^", r"\textasciicircum{}"),
    ]:
        s = s.replace(ch, rep)
    s = (
        s.replace("--", "-{}-")
        .replace("×", r"$\times$")
        .replace("±", r"$\pm$")
        .replace("–", "--")
        .replace("—", "---")
        .replace("<", "$<$")
        .replace(">", "$>$")
        .replace("≤", r"$\le$")
        .replace("≥", r"$\ge$")
    )
    return rf"\texttt{{{s}}}"


def md_inline_to_latex(line: str) -> str:
    """Convert one line of academic Markdown prose (with math, citations, code, bold/italics) to 7-bit ASCII LaTeX."""
    tokens: List[str] = []

    def _stash(tex_fragment: str) -> str:
        idx = len(tokens)
        tokens.append(tex_fragment)
        return f"@@TOK{idx}@@"

    # 1. Stash inline math $...$
    def _math_sub(m: re.Match) -> str:
        math_body = m.group(1)
        math_body = (
            math_body.replace("–", "-")
            .replace("×", r"\times ")
            .replace("±", r"\pm ")
            .replace("≤", r"\le ")
            .replace("≥", r"\ge ")
            .replace("→", r"\rightarrow ")
        )
        return _stash(f"${math_body}$")

    s = re.sub(r"\$([^$]+)\$", _math_sub, line)

    # 2. Stash Pandoc citations [@k1; @k2] -> \citep{k1,k2}
    def _cite_sub(m: re.Match) -> str:
        keys = re.findall(r"@([a-zA-Z0-9_:-]+)", m.group(1))
        return _stash(rf"\citep{{{','.join(keys)}}}")

    s = re.sub(r"\[(@[^\]]+)\]", _cite_sub, s)

    # 3. Stash inline code `...`
    s = re.sub(r"`([^`]+)`", lambda m: _stash(escape_code_span(m.group(1))), s)

    # 4. Plain text escaper (pure 7-bit ASCII)
    def _escape_plain(txt: str) -> str:
        t = txt
        t = (
            t.replace("&", r"\&")
            .replace("%", r"\%")
            .replace("#", r"\#")
            .replace("_", r"\_")
            .replace("~", r"\textasciitilde{}")
        )
        t = (
            t.replace("—", "---")
            .replace("–", "--")
            .replace("×", r"$\times$")
            .replace("±", r"$\pm$")
            .replace("≤", r"$\le$")
            .replace("≥", r"$\ge$")
            .replace("→", r"$\rightarrow$")
            .replace("ρ", r"$\rho$")
            .replace("°", r"$^\circ$")
            .replace("á", r"\'a")
            .replace("é", r"\'e")
            .replace("í", r"\'{\i}")
            .replace("ó", r"\'o")
            .replace("ú", r"\'u")
            .replace("ä", r"\"a")
            .replace("ö", r"\"o")
            .replace("ü", r"\"u")
            .replace("ç", r"\c{c}")
            .replace("ø", r"\o{}")
        )
        t = re.sub(r'"([^"]+)"', r"``\1''", t)
        return t

    def _bold_sub(m: re.Match) -> str:
        inner = m.group(1)
        inner = re.sub(
            r"\*([^*]+)\*",
            lambda im: _stash(rf"\textit{{{_escape_plain(im.group(1))}}}"),
            inner,
        )
        return _stash(rf"\textbf{{{_escape_plain(inner)}}}")

    s = re.sub(r"\*\*([^*]+)\*\*", _bold_sub, s)
    s = re.sub(
        r"\*([^*]+)\*",
        lambda m: _stash(rf"\textit{{{_escape_plain(m.group(1))}}}"),
        s,
    )

    # 5. Escape remaining plain text
    s = _escape_plain(s)

    # 6. Link Figure X, Table X, and Box 1 to \ref{...}
    fig_ref_map = {
        "1": "fig:tier1",
        "2": "fig:permanova",
        "3": "fig:collinearity",
        "4": "fig:speccurve",
        "5": "fig:concordance",
        "6": "fig:varpart",
    }
    tab_ref_map = {
        "1": "tab:design",
        "2": "tab:mixs12",
        "3": "tab:permanova",
        "4": "tab:genera",
        "5": "tab:varpart",
    }
    s = re.sub(
        r"\bFigure\s+([1-6])([A-D](?:--[A-D])?)?\b",
        lambda m: f"Figure~\\ref{{{fig_ref_map[m.group(1)]}}}{m.group(2) or ''}",
        s,
    )
    s = re.sub(
        r"\bTable\s+([1-5])\b",
        lambda m: f"Table~\\ref{{{tab_ref_map[m.group(1)]}}}",
        s,
    )
    s = re.sub(
        r"\bBox\s+1\b",
        lambda _: r"Box~\ref{box:protocol}",
        s,
    )

    # 7. Restore stashed tokens in reverse order
    for idx in range(len(tokens) - 1, -1, -1):
        s = s.replace(f"@@TOK{idx}@@", tokens[idx])
    return s


def build_latex_tables() -> Dict[str, str]:
    """Construct overflow-proof two-column `table*` environments for all 5 tables.

    Uses `makecell` wrapped headers, compact `\\tabcolsep`, `booktabs` column spanners,
    and `\\resizebox{\\textwidth}{!}{...}` on wide tables to guarantee zero `Overfull \\hbox`
    and zero column collisions without modifying `oup-contemporary.cls`.
    """
    t_mixs = r"""\begin{table*}[t]
\caption{Standardized ENA \texttt{read\_run} MIxS-12 compliance across 8,783 deduplicated public 16S rRNA BioSamples (407 BioProjects) separated into valid entries, pseudo-missing placeholders, and absent/unindexed attributes (BioProject-weighted study mean across 407 BioProjects: 57.91\%).}
\label{tab:mixs12}
\centering
\setlength{\tabcolsep}{4pt}
\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}} l r r r r r r}
\toprule
\makecell[l]{MIxS-12 Proxy\\Attribute} & \makecell[r]{All Valid\\(\%)} & \makecell[r]{Pseudo-\\Missing (\%)} & \makecell[r]{Absent /\\Unindexed (\%)} & \makecell[r]{Human Gut\\Valid (\%)} & \makecell[r]{Soil\\Valid (\%)} & \makecell[r]{Aquatic\\Valid (\%)} \\
\midrule
\texttt{instrument\_platform} & 100.00 & 0.00 & 0.00 & 100.00 & 100.00 & 100.00 \\
\texttt{library\_strategy} & 100.00 & 0.00 & 0.00 & 100.00 & 100.00 & 100.00 \\
\texttt{collection\_date} & 88.22 & 3.84 & 7.95 & 87.87 & 92.59 & 97.03 \\
\texttt{geo\_loc\_name} & 85.28 & 10.93 & 3.79 & 80.96 & 89.49 & 90.56 \\
\texttt{env\_medium} & 75.01 & 2.78 & 22.21 & 69.84 & 93.73 & 86.14 \\
\texttt{host} & 67.79 & 1.05 & 31.16 & 97.96 & 0.74 & 7.54 \\
\texttt{lat\_lon} & 58.82 & 0.00 & 41.18 & 43.56 & 77.76 & 86.67 \\
\texttt{env\_local\_scale} & 51.09 & 6.06 & 42.86 & 36.20 & 85.11 & 84.01 \\
\texttt{env\_broad\_scale} & 47.03 & 6.47 & 46.50 & 32.60 & 83.49 & 84.23 \\
\texttt{host\_sex} & 5.17 & 0.00 & 94.83 & 7.84 & 0.00 & 0.00 \\
\texttt{host\_body\_site} & 2.82 & 0.00 & 97.18 & 2.31 & 0.00 & 0.00 \\
\texttt{host\_status\_or\_disease} & 0.00 & 0.00 & 100.00 & 0.00 & 0.00 & 0.00 \\
\midrule
\textbf{Mean Across 12 Fields} & \textbf{56.77} & \textbf{2.59} & \textbf{40.64} & \textbf{54.93} & \textbf{60.24} & \textbf{61.35} \\
\bottomrule
\end{tabular*}
\end{table*}"""

    t_perm = r"""\begin{table*}[t]
\caption{Marginal PERMANOVA variance explained ($R^2$, analytical mean $\pm$ SD across 24 primary pipelines), significance rates ($p < 0.05$), and unadjusted PERMDISP (\texttt{betadisper}) dispersion heterogeneity rates across harmonized metadata states (\texttt{M0}, \texttt{M1}, \texttt{M2}), complete-case BMI deletion (\texttt{CC}), and year- and batch-disentangled \texttt{PRJNA642975} sub-cohorts. Unadjusted PERMDISP evaluates raw two-group dispersion on each row's sample subset independently of regression covariates (\texttt{M0}--\texttt{M2} share the same full-cohort dispersion test).}
\label{tab:permanova}
\centering
\setlength{\tabcolsep}{3.5pt}
\resizebox{\textwidth}{!}{%
\begin{tabular}{l r l r r r r r}
\toprule
\makecell[l]{Analytical Regime} & $n$ & \makecell[l]{Model Covariates} & \makecell[r]{Bray--Curtis $R^2$\\(Mean $\pm$ SD, \%)} & \makecell[r]{BC Sig.\\(\%)} & \makecell[r]{Aitchison $R^2$\\(Mean $\pm$ SD, \%)} & \makecell[r]{Aitch.\\Sig. (\%)} & \makecell[r]{Unadj. PERMDISP\\(BC / Ait, \%)} \\
\midrule
\multicolumn{8}{l}{\textbf{\texttt{PRJEB34168} (MS vs. Healthy Controls, $n = 65$; Complete-Case BMI $n = 52$)}} \\
\addlinespace[2pt]
\textbf{\texttt{M0} Unadjusted} & 65 & None & $4.17 \pm 0.41$ & 100.0 & $3.33 \pm 0.42$ & 95.8 & 0.0 / 0.0 \\
\textbf{\texttt{M1} Demographics} & 65 & Age, sex & $3.87 \pm 0.38$ & 100.0 & $3.36 \pm 0.40$ & 100.0 & 0.0 / 0.0 \\
\textbf{\texttt{M2} Full Imputed} & 65 & Age, sex, BMI (imp.), cat. year & \textbf{2.48 $\pm$ 0.23} & \textbf{0.0} & \textbf{2.26 $\pm$ 0.24} & \textbf{54.2} & 0.0 / 0.0 \\
\texttt{CC} Unadjusted & 52 & None (complete-case BMI) & $5.19 \pm 0.53$ & 100.0 & $4.18 \pm 0.48$ & 100.0 & 0.0 / 0.0 \\
\texttt{CC} Adjusted & 52 & Age, sex, BMI, cat. year & $2.53 \pm 0.26$ & 0.0 & $2.60 \pm 0.29$ & 41.7 & 0.0 / 0.0 \\
\midrule
\multicolumn{8}{l}{\textbf{\texttt{PRJNA642975} (ASD vs. Neurotypical Controls, $n = 86$)}} \\
\addlinespace[2pt]
\textbf{\texttt{M0} Unadjusted} & 86 & None & $10.45 \pm 2.14$ & 100.0 & $19.50 \pm 3.98$ & 100.0 & \textbf{100.0 / 100.0} \\
\textbf{\texttt{M1} Demographics} & 86 & Age, sex & $9.82 \pm 1.96$ & 100.0 & $18.61 \pm 3.60$ & 100.0 & \textbf{100.0 / 100.0} \\
\textbf{\texttt{M2} Batch+Year Adj.} & 86 & Age, sex, FASTQ batch, cat. year & \textbf{1.48 $\pm$ 0.18} & \textbf{0.0} & \textbf{0.84 $\pm$ 0.23} & \textbf{0.0} & \textbf{100.0 / 100.0} \\
\texttt{250 bp} Only (ASD vs NT) & 49 & Age, sex (batch- \& year-free) & $4.07 \pm 0.40$ & 54.2 & $4.40 \pm 0.61$ & 100.0 & \textbf{0.0 / 0.0} \\
\texttt{ASD 2019} Only (Short vs 250) & 16 & None (pure read-len., year fixed) & \textbf{24.08 $\pm$ 0.89} & \textbf{100.0} & \textbf{37.39 $\pm$ 2.38} & \textbf{100.0} & \textbf{0.0} / 75.0 \\
\texttt{ASD Short} Only (2018 vs 2019) & 37 & None (pure year, read-len. fixed) & \textbf{16.96 $\pm$ 0.93} & \textbf{100.0} & \textbf{16.05 $\pm$ 3.43} & \textbf{100.0} & 16.7 / \textbf{100.0} \\
\texttt{ASD} All (Short vs 250, Yr-Adj.) & 45 & Age, sex, cat. year (disease fixed) & \textbf{9.31 $\pm$ 0.43} & \textbf{100.0} & \textbf{7.63 $\pm$ 1.63} & \textbf{100.0} & 79.2 / \textbf{100.0} \\
\bottomrule
\end{tabular}%
}
\end{table*}"""

    t_gen = r"""\begin{table*}[t]
\caption{Genus-level differential abundance sensitivity ($q < 0.05$) across harmonized \texttt{M0}, \texttt{M1}, and categorical-year \texttt{M2} states (up to 240 specifications per state) paired with disentangled sub-cohort restrictions (\texttt{250 bp}-only ASD vs. NT, $n = 49$; year-matched 2019-only ASD read-length contrast, $n = 16$; read-length-matched short-only ASD 2018 vs. 2019 contrast, $n = 37$) and complete-case (\texttt{CC}, $n = 52$) validation.}
\label{tab:genera}
\centering
\setlength{\tabcolsep}{3.5pt}
\resizebox{\textwidth}{!}{%
\begin{tabular}{l l l l l >{\raggedright\arraybackslash}p{6.8cm}}
\toprule
\makecell[l]{Genus} & \makecell[l]{Published Claim} & \makecell[l]{\texttt{M0} Unadj.\\(\texttt{+pos/-neg})} & \makecell[l]{\texttt{M1} Age+Sex\\(\texttt{+pos/-neg})} & \makecell[l]{\texttt{M2} Full Adj.\\(\texttt{+pos/-neg})} & \makecell[l]{Disentangled Sub-Cohort / CC Validation\\(10\% Prev., 120 Specs)} \\
\midrule
\multicolumn{6}{l}{\textbf{\texttt{PRJEB34168} (MS, $n = 65$)}} \\
\addlinespace[2pt]
\textit{Coprococcus} & Depleted in MS \citep{choileain2020cxcr3} & 9.2\% (\texttt{+0/-22}) & 9.6\% (\texttt{+0/-23}) & \textbf{0.0\% (\texttt{+0/-0})} & \texttt{CC\_unadj} 15.8\% (\texttt{-19}) $\rightarrow$ \texttt{CC\_adj} \textbf{0.0\%} (med $-1.80$) \\
\addlinespace[3pt]
\textit{Bacteroides} & Not significant & 5.8\% (\texttt{+14/-0}) & \textbf{0.0\% (\texttt{+0/-0})} & \textbf{0.0\% (\texttt{+0/-0})} & \texttt{CC\_unadj} 4.2\% $\rightarrow$ \texttt{CC\_adj} \textbf{0.0\%} (med $+0.48$) \\
\addlinespace[3pt]
\textit{Paraprevotella} & Not significant & 15.7\% (\texttt{+0/-36}) & 26.6\% (\texttt{+0/-51}) & 23.5\% (\texttt{+16/-38}) & \texttt{CC\_adj}: 20.0\% (\texttt{+4/-19}, med $-4.83$); \texttt{M2} flip = \texttt{ANCOM-BC2} vs \texttt{DESeq2} \\
\midrule
\multicolumn{6}{l}{\textbf{\texttt{PRJNA642975} (ASD, $n = 86$)}} \\
\addlinespace[2pt]
\textit{Bacteroides} & Depleted in ASD \citep{cao2021dysbiotic} & 96.7\% (\texttt{+0/-232}) & 99.2\% (\texttt{+0/-238}) & \textbf{0.0\% (\texttt{+0/-0})} & \texttt{250 bp}: \textbf{0.0\%} (med $-0.36$); \textbf{2019 Read-Len}: \textbf{78.3\% (\texttt{-2.96})}; \textbf{2018 vs 2019 Year}: \textbf{88.3\% (\texttt{+2.65})} \\
\addlinespace[3pt]
\textit{Faecalibacterium} & Core commensal & 96.7\% (\texttt{+0/-232}) & 92.1\% (\texttt{+0/-221}) & \textbf{0.0\% (\texttt{+0/-0})} & \texttt{250 bp}: \textbf{0.0\%} (med $-0.11$); 2019 Read-Len: 5.8\% (\texttt{-1.14}); Short Year: \textbf{0.0\%} (\texttt{+0.12}) \\
\addlinespace[3pt]
Uncl. \textit{Lachnospiraceae} & Depleted in ASD \citep{cao2021dysbiotic} & 66.2\% (\texttt{+30/-129}) & 67.5\% (\texttt{+28/-134}) & \textbf{2.1\% (\texttt{+0/-5})} & \texttt{250 bp}: \textbf{0.0\%} (med $-0.39$); 2019 Read-Len: 15.8\% (\texttt{-0.83}); Short Year: 5.0\% (\texttt{+0.40}) \\
\addlinespace[3pt]
\textit{Akkermansia} & Mucin-degrading & 63.8\% (\texttt{+153/-0}) & 42.7\% (\texttt{+96/-0}) & \textbf{40.0\% (\texttt{+0/-96})} & \texttt{250 bp} Adj.: \textbf{32.5\% (\texttt{+0/-39}, $-2.35$)} (Unadj.: 5.8\%); \textbf{Short Year}: \textbf{80.0\% (\texttt{+3.57})}; 2019 Read-Len: \texttt{+1.49} \\
\addlinespace[3pt]
\textit{Prevotella} & Gut enterotype & 12.0\% (\texttt{+24/-0}) & 7.1\% (\texttt{+14/-0}) & \textbf{38.8\% (\texttt{+0/-76})} & \texttt{250 bp}: \textbf{21.0\% (\texttt{+0/-21}, $-1.86$)}; \textbf{Short Year}: \textbf{60.0\% (\texttt{+2.75})}; 2019 Read-Len: 1.0\% (\texttt{+0.50}) \\
\addlinespace[3pt]
\textit{Acinetobacter} & Opportunistic & 100.0\% (\texttt{+240/-0}) & 100.0\% (\texttt{+240/-0}) & 18.3\% (\texttt{+12/-32}) & \texttt{250 bp}: 40.0\% (\texttt{+16/-0}, $+1.44$, 40 specs); \textbf{2019 Read-Len}: \textbf{91.7\% (\texttt{+4.10})}; Short Year: 5.0\% (\texttt{+0.10}) \\
\bottomrule
\end{tabular}%
}
\end{table*}"""

    t_vp = r"""\begin{table*}[t]
\caption{Single-axis pairwise concordance (mean non-empty Jaccard similarity of $q < 0.05$ sets and Spearman $\rho$) and descriptive orthogonal sum-of-squares variance decomposition ($\eta^2$, median across core genera, and nonparametric rank-transformed $\eta^2$, summing identically to 100.0\%) across Block 1 (1,080 balanced core specs, all 15 two-way pairs), Block 2 (720 4-DB specs incl. \texttt{Greengenes 13\_8}), and Block 3 (360 QIIME 2 version-isolation specs).}
\label{tab:varpart}
\centering
\setlength{\tabcolsep}{3pt}
\resizebox{\textwidth}{!}{%
\begin{tabular}{l r r r r r r r r}
\toprule
& \multicolumn{4}{c}{\textbf{\texttt{PRJEB34168} (MS, $n = 65$)}} & \multicolumn{4}{c}{\textbf{\texttt{PRJNA642975} (ASD, $n = 86$)}} \\
\cmidrule(lr){2-5}\cmidrule(lr){6-9}
\makecell[l]{Analytical Factor /\\Component} & \makecell[r]{Jaccard /\\$\rho$} & \makecell[r]{Native \texttt{LFC}\\$\eta^2$ [Med] (\%)} & \makecell[r]{Rank \texttt{LFC}\\$\eta^2$ (\%)} & \makecell[r]{\texttt{-log10 p}\\$\eta^2$ [Rank] (\%)} & \makecell[r]{Jaccard /\\$\rho$} & \makecell[r]{Native \texttt{LFC}\\$\eta^2$ [Med] (\%)} & \makecell[r]{Rank \texttt{LFC}\\$\eta^2$ (\%)} & \makecell[r]{\texttt{-log10 p}\\$\eta^2$ [Rank] (\%)} \\
\midrule
\textbf{DAA Method (5)} & \textbf{0.065 / 0.689} & \textbf{33.99} [35.27] & \textbf{34.86} & \textbf{27.85} [28.45] & \textbf{0.286} / 0.844 & 19.51 [16.67] & 19.48 & 19.72 [17.41] \\
\textbf{Metadata (\texttt{M0}/\texttt{M1}/\texttt{M2})} & 0.229 / 0.813 & 20.97 [21.28] & 21.74 & 13.87 [14.78] & 0.355 / \textbf{0.423} & \textbf{43.72} [52.51] & \textbf{43.41} & \textbf{33.36} [40.50] \\
\textbf{Reference DB (3 core)} & 0.153 / 0.854 & 4.80 [0.16] & 5.05 & 3.25 [3.89] & 0.399 / 0.844 & 6.92 [0.02] & 6.40 & 1.88 [1.70] \\
\textbf{Denoiser / OTU (3)} & 0.230 / 0.793 & 3.84 [2.30] & 3.78 & 3.21 [2.91] & 0.365 / 0.832 & 4.48 [2.36] & 4.19 & 4.70 [4.74] \\
\textbf{QC Trimming (2)} & 0.618 / 0.909 & 1.16 [0.40] & 1.03 & 0.61 [0.51] & 0.851 / 0.957 & 0.16 [0.04] & 0.19 & 0.08 [0.12] \\
\textbf{Prevalence Filter (2)} & 0.719 / 0.999 & 0.01 [0.01] & 0.01 & 0.03 [0.02] & 0.828 / 0.986 & 0.08 [0.06] & 0.07 & 0.21 [0.08] \\
\textbf{All 15 Two-Way Interactions} & --- & \textbf{25.85} [25.14] & \textbf{23.54} & \textbf{32.14} [29.70] & --- & \textbf{21.20} [17.40] & \textbf{21.47} & \textbf{29.79} [25.15] \\
\textbf{Higher-Order ($\ge 3$-Way)} & --- & 9.38 [9.62] & 9.98 & 19.04 [19.73] & --- & 3.92 [3.36] & 4.79 & 10.27 [10.31] \\
\midrule
\textit{Block 2: 4 DBs incl. \texttt{GG 13\_8}} & \textit{(360 specs/coh.)} & \textit{7.45 (DAA 32.69)} & \textit{7.44} & \textit{4.80} [5.09] & \textit{(360 specs/coh.)} & \textit{7.74 (Meta 44.97)} & \textit{6.94} & \textit{4.23} [4.23] \\
\textit{Block 3: QIIME 2 Version (2)} & \textbf{0.999 / 1.000} & \textbf{0.00} \textit{(180 specs)} & \textbf{0.00} & \textbf{0.00} [0.00] & \textbf{0.997 / 1.000} & \textbf{0.00} \textit{(180 specs)} & \textbf{0.00} & \textbf{0.00} [0.00] \\
\bottomrule
\end{tabular}%
}
\begin{tablenotes}
\item Block 1 spans 21 (\texttt{PRJEB34168}) and 33 (\texttt{PRJNA642975}) ubiquitous core genera across all 540 balanced cells per cohort; Block 2 spans 16 and 28 genera across 360 cells; Block 3 spans 61 and 85 genera across 180 cells.
\end{tablenotes}
\end{table*}"""

    t_design = r"""\begin{table*}[t]
\caption{Seven-axis analytical multiverse design encompassing 48 primary genus matrices (24 per cohort), three strictly balanced orthogonal factorial blocks (Block 1: 1,080 core specs; Block 2: 720 4-DB specs; Block 3: 360 version-isolation specs), and 1,440 total multivariable DAA specifications.}
\label{tab:design}
\centering
\setlength{\tabcolsep}{4pt}
\begin{tabularx}{\textwidth}{l r >{\raggedright\arraybackslash}p{3.9cm} L}
\toprule
Analytical Axis & Levels & Evaluated Settings & Design Role and Execution Parameters \\
\midrule
\textbf{1. Quality Trimming} & 2 & \texttt{QC\_lenient}, \texttt{QC\_strict} & \texttt{truncQ = 2} vs. \texttt{20} (\texttt{DADA2}); \texttt{minQ = 4} vs. \texttt{20} (\texttt{Deblur}/\texttt{VSEARCH}); cohort-calibrated truncation \\
\textbf{2. Denoiser / OTU} & 3 & \texttt{DADA2}, \texttt{Deblur}, \texttt{VSEARCH\_97} & ASV error model (4 threads), sOTU (2 jobs), 97\% de-novo OTU + \texttt{uchime-denovo} (4 threads) \\
\textbf{3. Reference Database} & 4 & \texttt{SILVA 138.2}, \texttt{SILVA 138}, \texttt{GG2 2024.09}, \texttt{GG 13\_8} & V4 (\texttt{515F--806R}) Naive Bayes classifiers (\texttt{classify-sklearn}, batch size 2,000, 1 worker) \\
\textbf{4. QIIME 2 Release} & 2 & \texttt{2026.10}, \texttt{2024.5} & Block 1 Core (18 tables: $2\text{ QC} \times 3\text{ Denoiser} \times 3\text{ Modern DBs}$) + \texttt{GG 13\_8} (3) + \texttt{2024.5} (3) \\
\textbf{5. Metadata State} & 3 & \texttt{M0}, \texttt{M1}, \texttt{M2} & Harmonized: unadjusted (\texttt{M0}), \texttt{age + sex} (\texttt{M1}), full clinical/categorical-year/batch (\texttt{M2}) \\
\textbf{6. Multivariable DAA} & 5 & \texttt{ALDEx2}, \texttt{ANCOM-BC2}, \texttt{DESeq2}, \texttt{LinDA}, \texttt{MaAsLin2} & Joint covariate estimation on native $\log_2\text{FC}$ scale; BH-FDR ($q < 0.05$); fixed seed 42 \\
\textbf{7. Prevalence Filter} & 2 & \texttt{5\%}, \texttt{10\%} & Minimum non-zero sample fraction per genus; \texttt{Unassigned} reads excluded prior to DAA testing \\
\bottomrule
\end{tabularx}
\end{table*}"""

    b_protocol = r"""\begin{protocolbox*}[t]
\caption{Actionable Four-Stage Curation, Sequence Forensics, and Minimal Multiverse Protocol for Reusing Public 16S rRNA Clinical Cohorts.}
\label{box:protocol}
\begin{mdframed}[linewidth=0.8pt,linecolor=jcolour,backgroundcolor=jcolour!4,innerleftmargin=9pt,innerrightmargin=9pt,innertopmargin=7pt,innerbottommargin=7pt]
\fontsize{7.2pt}{9.6pt}\selectfont
\setlength{\parskip}{1.5pt}%
\setlength{\parindent}{0pt}%
{\bfseries\color{jcolour}Stage 1: Pre-Download Repository \& Native XML Curation}\par
\textbf{Target Data \& Attributes:} Deduplicate ENA \texttt{read\_run} by BioSample (56.77\% sample / 57.91\% study MIxS-12 valid); parse native BioSample XML \texttt{$<$SAMPLE\_ATTRIBUTE$>$}, \texttt{$<$TITLE$>$}, and \texttt{$<$DESCRIPTION$>$} for canonical \texttt{host\_disease} (1.0\% / 2.17\%), custom keys (\texttt{host\_disease\_stat}, \texttt{Group}, \texttt{ref\_biomaterial}, \texttt{host\_genotype}, \texttt{Submitter Id}), and unindexed \texttt{sex}, \texttt{age}, and \texttt{body\_mass\_index}.\par
\textbf{Quantitative Red-Flag Triggers:} Match against 33 pseudo-missing placeholder tokens/prefixes (\texttt{missing}, \texttt{not applicable}, \texttt{not collected}, \texttt{unknown}, \texttt{na}, \texttt{missing:*}; 10.93\% of \texttt{geo\_loc\_name}); verify \texttt{lat\_lon} against country bounding boxes (1.21\% mismatch); audit 2014--2026 release and collection eras (4.0-yr median lag; persistent 68.69\% vs. 90.65\% Shared-8 gap).\par
\textbf{Concrete Remediation \& Execution Rule:} Recover the 27.0\% (26.09\% study-weighted) buried labels via rule/LLM parsing cross-checked against primary publications; enforce a hard stop at the 72.0\% (71.74\% study-weighted) true-omission ceiling and retrieve clinical supplementary tables rather than guessing phenotypes.\par
\vspace{3pt}{\color{jcolour!35}\hrule height 0.4pt}\vspace{4pt}%
{\bfseries\color{jcolour}Stage 2: Pre-Denoising FASTQ Sequence Forensics}\par
\textbf{Target Data \& Attributes:} Profile MD5-verified raw FASTQ files per sample prior to denoising: R1/R2 read-length quantiles (251 bp uniform vs. 184/190 vs. 250 bp split), \texttt{515F}/\texttt{806R} 5$'$ primer overhang rates, Phred decay curves, and \texttt{collection\_year} $\times$ \texttt{diagnosis} plus covariate-missingness cross-tabulations (even when published wet-lab protocols appear uniform).\par
\textbf{Quantitative Red-Flag Triggers:} Group-imbalanced read length or primer trimming ($\chi^2$ / Fisher's $p < 0.05$; e.g., 82.2\% short ASD vs. 0.0\% NT); non-MCAR covariate missingness (13/39 controls vs. 0/26 MS missing BMI, $p = 0.00087$); heterogeneous multivariate dispersion via \texttt{betadisper} ($p < 0.05$; Aitchison $F = 384.17$).\par
\textbf{Concrete Remediation \& Execution Rule:} Run \texttt{cutadapt} (\texttt{-{}-p-no-discard-untrimmed}, \texttt{-{}-p-minimum-length 150}) and calibrate truncation to post-trim 5th-percentile lengths (180/160 bp); model temporal waves strictly as \texttt{factor(collection\_year)} (verify QR full rank and $\text{VIF} \le 5.32$); validate full-cohort \texttt{M2} against homogeneous-length (250 bp, $n = 49$) and year-matched sub-cohorts.\par
\vspace{3pt}{\color{jcolour!35}\hrule height 0.4pt}\vspace{4pt}%
{\bfseries\color{jcolour}Stage 3: Upstream Processing \& Taxonomy Hygiene}\par
\textbf{Target Data \& Attributes:} Configure ASV/sOTU denoising (\texttt{DADA2} or \texttt{Deblur}) and V4 classification (\texttt{SILVA 138.2} or \texttt{Greengenes2 2024.09}; avoid legacy \texttt{Greengenes 13\_8} [14.78\%--21.77\% unclassified genera]) in version-locked environments ($\le 14$ GB RAM ceiling; observed peak RSS 5.98 GiB).\par
\textbf{Quantitative Red-Flag Triggers:} Aggressive \texttt{DADA2} \texttt{truncQ = 20} cleavage on early-decaying R2 reads (96.1\% merged-read loss [2.66M to 103.7k] in \texttt{PRJEB34168}); de-novo 97\% \texttt{VSEARCH} OTU clustering on bimodal read lengths ($12\text{--}18\times$ inflation [27,345--31,133 OTUs] in \texttt{PRJNA642975}); unstripped \texttt{Greengenes2} clade suffixes depressing cross-DB Jaccard to 0.174--0.194.\par
\textbf{Concrete Remediation \& Execution Rule:} Prefer \texttt{DADA2} \texttt{truncQ = 2} with Phred-calibrated \texttt{truncLen} (or \texttt{Deblur}); strip rank prefixes, legacy brackets, and polyphyletic suffixes (\texttt{Bacteroides\_H\_857956} $\rightarrow$ \texttt{Bacteroides}) for $+0.145$ to $+0.149$ Jaccard gain. Safe to upgrade \texttt{QIIME 2} (\texttt{dada2} 1.30.0$\rightarrow$1.38.0, \texttt{vsearch} 2.22.1$\rightarrow$2.30.4, \texttt{cutadapt} 4.9$\rightarrow$5.2, \texttt{scikit-learn} 1.4.2$\rightarrow$1.7.1, \texttt{deblur} 1.1.1 fixed; 0.00\% variance) when CLI flags and retrained classifiers match.\par
\vspace{3pt}{\color{jcolour!35}\hrule height 0.4pt}\vspace{4pt}%
{\bfseries\color{jcolour}Stage 4: Practical Minimal Multiverse (8--16 Specs)}\par
\textbf{Target Data \& Attributes:} Execute a compact 8--16-specification factorial grid instead of 1,440 runs: 1--2 clean primary tables (\texttt{DADA2} \texttt{truncQ = 2} + \texttt{SILVA 138.2} [$\pm$ \texttt{Deblur} or suffix-stripped \texttt{GG2 2024.09}]) $\times$ 2 adjusted covariate models (\texttt{M1} vs. categorical-batch/year \texttt{M2} [plus \texttt{CC\_adjusted}]) $\times$ 2 prevalence thresholds (5\%, 10\%) $\times$ 2 distinct DAA families.\par
\textbf{Quantitative Red-Flag Triggers:} Complete-case deletion on non-MCAR covariates ($+24.5\%$ Bray--Curtis $R^2$ inflation to 5.19\%); FWL-violating two-stage covariate residualization; unlogged \texttt{ANCOM-BC2} sparse-stratum \texttt{NA} values (2.72\%--66.01\%) or \texttt{DESeq2} Cook's censoring (1.83\%--11.80\%); directional sign flips (13.05\%--17.07\% of ever-significant genera).\par
\textbf{Concrete Remediation \& Execution Rule:} Estimate exposure and confounders jointly in full-rank models pairing $\ge 1$ triad estimator (\texttt{ALDEx2}, \texttt{LinDA}, or \texttt{MaAsLin2}; $\rho = 0.93\text{--}0.99$) with \texttt{ANCOM-BC2} or \texttt{DESeq2}; mask \texttt{ANCOM-BC2} \texttt{NA}-LFC rows before BH-FDR and report censoring rates; claim biomarkers only when $\log_2\text{FC}$ sign and $q < 0.05$ agree across families, 5\%/10\% prevalence, and dispersion-clean sub-cohorts.\par
\end{mdframed}
\end{protocolbox*}"""

    return {
        "Table 1": t_design,
        "Table 2": t_mixs,
        "Table 3": t_perm,
        "Table 4": t_gen,
        "Table 5": t_vp,
        "Box 1": b_protocol,
    }


def build_figure_block(stem: str) -> str:
    label, cap = FIG_META[stem]
    return (
        f"\\begin{{figure*}}[t]\n"
        f"\\centering\n"
        f"\\includegraphics[width=\\textwidth]{{{stem}}}\n"
        f"\\caption{{{cap}}}\n"
        f"\\label{{{label}}}\n"
        f"\\end{{figure*}}"
    )


def convert_md_section_to_latex(md_block: str, tables_map: Dict[str, str]) -> str:
    """Convert a structured Markdown body section (paragraphs, lists, tables, figures, subheadings) into LaTeX."""
    lines = md_block.splitlines()
    out: List[str] = []
    in_itemize = False
    in_enumerate = False
    skip_table = False

    def _close_lists() -> None:
        nonlocal in_itemize, in_enumerate
        if in_itemize:
            out.append(r"\end{itemize}")
            in_itemize = False
        if in_enumerate:
            out.append(r"\end{enumerate}")
            in_enumerate = False

    i = 0
    while i < len(lines):
        raw = lines[i].strip()

        if raw.startswith("|") or raw.startswith(">"):
            _close_lists()
            skip_table = True
            i += 1
            continue
        if skip_table and not raw:
            i += 1
            continue
        if raw.startswith(("*Table ", "*Box ")):
            m_t = re.match(r"\*((?:Table\s+[1-5]|Box\s+1))\.", raw)
            if m_t and m_t.group(1) in tables_map:
                out.append(tables_map[m_t.group(1)])
                out.append("")
            skip_table = False
            i += 1
            continue
        skip_table = False

        if raw.startswith("![Figure"):
            _close_lists()
            m_f = re.search(r"results/figures/(fig\d+_[a-z0-9_]+)\.png", raw)
            if m_f:
                out.append(build_figure_block(m_f.group(1)))
                out.append("")
            while i + 1 < len(lines) and (
                not lines[i + 1].strip() or lines[i + 1].strip().startswith("*Figure ")
            ):
                i += 1
                if lines[i].strip().startswith("*Figure "):
                    break
            i += 1
            continue

        if not raw:
            _close_lists()
            out.append("")
            i += 1
            continue

        if raw.startswith("### "):
            _close_lists()
            heading = re.sub(r"^\d+\.\d+\s+", "", raw[4:].strip())
            out.append(rf"\subsection{{{md_inline_to_latex(heading)}}}")
            out.append("")
            i += 1
            continue

        if raw.startswith("- "):
            if in_enumerate:
                out.append(r"\end{enumerate}")
                in_enumerate = False
            if not in_itemize:
                out.append(r"\begin{itemize}")
                in_itemize = True
            out.append(rf"\item {md_inline_to_latex(raw[2:].strip())}")
            i += 1
            continue

        m_enum = re.match(r"^\d+\.\s+(.*)$", raw)
        if m_enum:
            if in_itemize:
                out.append(r"\end{itemize}")
                in_itemize = False
            if not in_enumerate:
                out.append(r"\begin{enumerate}")
                in_enumerate = True
            out.append(rf"\item {md_inline_to_latex(m_enum.group(1).strip())}")
            i += 1
            continue

        _close_lists()
        out.append(md_inline_to_latex(raw))
        i += 1

    _close_lists()
    return "\n".join(out).strip()


def extract_master_sections(master_text: str) -> Dict[str, str]:
    def _sec(hdr: str) -> str:
        m = re.search(rf"(?ms)^{hdr}\s*\n(.*?)(?=^##\s+|\Z)", master_text)
        if not m:
            raise ValueError(f"Missing master section: {hdr}")
        return re.sub(r"(?m)^---\s*$", "", m.group(1)).strip()

    return {
        "intro": _sec(r"##\s+1\.\s+Introduction"),
        "methods": _sec(r"##\s+2\.\s+Methods"),
        "results": _sec(r"##\s+3\.\s+Results"),
        "discussion": _sec(r"##\s+4\.\s+Discussion"),
        "conclusions": _sec(r"##\s+5\.\s+Conclusions"),
    }


def _build_document_tex(preprint: bool = False) -> str:
    """Build either official GigaScience (`preprint=False`) or neutral Preprint (`preprint=True`) LaTeX."""
    master_text = MASTER_MD.read_text(encoding="utf-8")
    secs = extract_master_sections(master_text)
    tables_map = build_latex_tables()

    bg_tex = convert_md_section_to_latex(secs["intro"], tables_map)
    analyses_tex = convert_md_section_to_latex(secs["results"], tables_map)
    disc_tex = convert_md_section_to_latex(secs["discussion"], tables_map)
    methods_tex = convert_md_section_to_latex(secs["methods"], tables_map)

    # Structured Abstract (<= 250 words; ~238 words; zero citations; Phase 11 anti-obviousness + minimal multiverse)
    abstract_tex = (
        r"\textbf{Background:} Reusing public 16S rRNA datasets underpins microbiome biomarker discovery, "
        r"yet generic calls for metadata harmonization and multi-method testing lack an end-to-end "
        r"priority ranking. "
        r"\textbf{Results:} Auditing 8,783 unique public 16S BioSamples (407 BioProjects) and 400 native "
        r"BioSample XMLs revealed 56.77\% sample-level (57.91\% BioProject-weighted) Minimum Information "
        r"about any (x) Sequence compliance; among human XMLs, 1.0\% used canonical "
        r"\texttt{host\_disease} (2.17\% study-weighted), 27.0\% buried labels in custom keys or titles, "
        r"and 72.0\% omitted clinical status. Propagating three harmonized metadata states (categorical "
        r"collection year) across 48 pipelines, 288 multivariate variance models with dispersion checks, "
        r"and 1,440 multivariable differential abundance specifications across two mechanistic boundary "
        r"gut cohorts exposed a two-layer batch in autism cohort \texttt{PRJNA642975} despite complete "
        r"demographics and uniform published wet-lab protocols: an undocumented read-length split "
        r"(82.2\% of cases at 184--190 bp versus 100.0\% of controls at 250 bp) plus a 2018-versus-2019 "
        r"wave. Full adjustment and 250 bp restriction ($n = 49$; homogeneous dispersion) both abolished "
        r"\textit{Bacteroides} depletion (96.7\% to 0.0\%) and reversed \textit{Akkermansia} to depletion; "
        r"year-matched 2019-only contrasts ($n = 16$) confirmed 24.08\%--37.39\% variance from read length "
        r"alone. Descriptive orthogonal decomposition across three balanced blocks established "
        r"context-dependent regime inversion: estimator choice led uniform \texttt{PRJEB34168} (33.99\%; "
        r"34.86\% rank) whereas metadata curation dominated \texttt{PRJNA642975} (43.72\%; 43.41\% rank), "
        r"with QIIME 2 versioning at 0.00\%. "
        r"\textbf{Conclusions:} Our actionable four-stage curation, sequence-forensics, and "
        r"8--16-specification minimal multiverse protocol translates these thresholds into reproducible "
        r"clinical practice."
    )

    data_desc_tex = (
        r"This study integrates two complementary public microbiome data resources curated for full local "
        r"and cloud reproducibility. At Tier 1, we assembled a deduplicated repository-wide metadata "
        r"benchmark comprising 8,783 unique Illumina 16S rRNA amplicon BioSamples across 407 BioProjects "
        r"retrieved from the European Nucleotide Archive (ENA) across human gut ($n = 4,500$), human "
        r"non-gut ($n = 1,486$), soil ($n = 1,484$), and aquatic ($n = 1,313$) habitats "
        r"\citep{nijsse2023fair,oderman2026sra}, paired with BioProject-weighted sensitivity metrics and a "
        r"deterministic stratified sample of 400 native BioSample XML documents retrieved directly from the "
        r"EBI/ENA Browser XML API. At Tier 2, we curated MD5-verified paired-end Illumina V4 "
        r"(\texttt{515F--806R}) raw FASTQ archives (302 files; 1.365 GB), three harmonized sample-metadata "
        r"matrices (\texttt{M0}, \texttt{M1}, \texttt{M2}), 48 primary pipeline feature and genus count "
        r"tables, 1,440 multivariable differential abundance outputs, 720 community PERMANOVA models, and "
        r"336 PERMDISP (\texttt{betadisper}) evaluations across two published clinical case-control "
        r"cohorts: relapsing-remitting multiple sclerosis (\texttt{PRJEB34168} / \texttt{ERP117035}, "
        r"$n = 65$) \citep{choileain2020cxcr3} and pediatric autism spectrum disorder (\texttt{PRJNA642975} "
        r"/ \texttt{SRP269299}, $n = 86$) \citep{cao2021dysbiotic}. All derived datasets, environment "
        r"lockfiles, unit-tested scripts, and SHA256 checksums are openly archived for reuse in "
        r"benchmarking metadata harmonizers and differential abundance workflows."
    )

    potential_imp_tex = (
        convert_md_section_to_latex(secs["conclusions"], tables_map)
        + "\n\n"
        + r"Beyond 16S rRNA case-control reanalyses, our four-stage curation and 8--16-specification "
        r"minimal multiverse protocol (Box~\ref{box:protocol}) carries immediate implications for public "
        r"nucleotide archive infrastructure, automated metadata curation, and clinical trial microbiome "
        r"endpoints. Integrating automated FASTQ geometry profiling---recording empirical read-length "
        r"quantiles, adapter/primer overhang rates, and Phred decay curves as immutable SRA and ENA RunInfo "
        r"attributes at submission time---would expose hidden preprocessing splits before secondary "
        r"investigators download terabytes of sequencing data \citep{ke2026fair}. Similarly, coupling large "
        r"language model BioSample text harmonizers \citep{ikeda2025biosample,li2026metaharmonizer,"
        r"sundaram2026recall} with hard 72.0\% true-omission stop gates, sequence-level batch detectors, "
        r"and compact two-family multivariable multiverse checks can provide a standardized quality gate "
        r"for shotgun metagenomic, mycobiome, and virome biomarker syntheses."
    )

    if preprint:
        banner_comment = (
            "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n"
            "% Neutral Preprint (bioRxiv) LaTeX Edition\n"
            "% Built deterministically via scripts/11_build_gigascience_latex.py\n"
            "% Uses oup-contemporary.cls unmodified with neutral preprint header\n"
            "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%"
        )
        journal_block = r"""\jname{Preprint}
\jlogo{}
\definecolor{jcolour}{RGB}{36,84,126}
\papercat{Research Preprint}"""
        preview_toggle_default = r"\usepreviewfigsfalse"
        preprint_header_patch = r"""
% Neutralize journal/publisher logos and deduplicate Page 1 preprint header without editing oup-contemporary.cls
\makeatletter
\fancyhead[LE]{%
  \hspace*{12pt}%
  \fontsize{7.8pt}{10pt}\selectfont%
  \color{jcolour}%
  \textbf{\thepage}%
  \hspace{1em}\raisebox{-0.5pt}{|}\hspace{1em}%
  \textit{\@jname}, \@jyear%
}
\AddToHook{begindocument/end}{%
  \renewcommand{\@maketitle}{%
    \textblockorigin{4pc+6.64pt}{4pc+6pt}%
    \begin{textblock*}{\textwidth}(0pt,0pt)
      {\fontsize{11pt}{13pt}\bfseries\color{jcolour}PREPRINT}%
      \hspace{0.75em}{\color{black!35}|}\hspace{0.75em}%
      {\fontsize{8pt}{10pt}\color{black!70}Not Certified by Peer Review}%
      \hfill%
      {\fontsize{8pt}{10pt}\color{black!65}\@jyear\ $\cdot$\ pp.\ \@jstartpage--\pageref{LastPage}}\par
      \vspace{4pt}%
      {\color{black!15}\rule{\textwidth}{1.5pt}}%
    \end{textblock*}%
    \null\vspace*{\dimexpr 7pc-5pc\relax}%
    \raggedright%
    {\fontsize{13pt}{15pt}\selectfont%
      \ifpdf\textls[180]{\relsize{-1}\MakeUppercase{\@papercat}}%
      \else\relsize{-1}\MakeUppercase{\@papercat}\fi\par}%
    \vspace{\dimexpr 22pt-16pt\relax}%
    {\fontsize{18pt}{26pt}\bfseries\color{jcolour}\@title\par}%
    \vspace{\dimexpr 24pt-13pt\relax}%
    \@author\par
    \vspace{\dimexpr 15.5pt-1em}%
    {{\renewcommand{\authfn}[1]{\textsuperscript{\fnsymbolmult{##1}}}%
      \fontsize{6.5pt}{9.5pt}\selectfont\@authnotes\par}}%
    \vspace{\dimexpr 14pt-3pt-1em\relax}%
  }%
}
\makeatother"""
        data_avail_target = r"for open community reuse and permanent archival cross-linking."
        abbreviations_tex = (
            r"ALDEx2: ANOVA-Like Differential Expression tool version 2; ANCOM-BC2: Analysis of Compositions "
            r"of Microbiomes with Bias Correction 2; ASD: autism spectrum disorder; ASV: amplicon sequence "
            r"variant; BH-FDR: Benjamini--Hochberg false discovery rate; BMI: body mass index; CLR: centered "
            r"log-ratio; DAA: differential abundance analysis; ENA: European Nucleotide Archive; FAIR: Findable, "
            r"Accessible, Interoperable, and Reusable; FWL: Frisch--Waugh--Lovell; GTDB: Genome Taxonomy "
            r"Database; LFC: log2 fold change; LLM: large language model; MIxS: Minimum Information about any "
            r"(x) Sequence; NT: neurotypical; OTU: operational taxonomic unit; PERMANOVA: permutational "
            r"multivariate analysis of variance; PERMDISP: permutational analysis of multivariate dispersions; "
            r"QC: quality control; REML: restricted maximum likelihood; RRMS: relapsing-remitting multiple "
            r"sclerosis; RSS: resident set size; sOTU: sub-operational taxonomic unit; SRA: Sequence Read "
            r"Archive; TSS: total-sum scaling; VIF: variance inflation factor."
        )
        ai_disclosure_tex = (
            r"In compliance with ICMJE and open preprint transparency guidelines on Generative AI and "
            r"AI-Assisted Technologies, the authors provide the following three-point disclosure: "
            r"(1) \textbf{Model and Tool Identification:} The authors utilized the Google Antigravity agentic "
            r"integrated development environment powered by Google Gemini large language models during "
            r"November--December 2026. (2) \textbf{Scope and Sections of Use:} Assistance was restricted to "
            r"Python, R, and \LaTeX{} pipeline script implementation (\texttt{Methods} and supporting source "
            r"code), automated unit-test suite generation, and English prose polishing and structural "
            r"formatting across the \texttt{Abstract}, \texttt{Background}, \texttt{Data Description}, "
            r"\texttt{Analyses}, \texttt{Discussion}, \texttt{Potential implications}, and \texttt{Methods} "
            r"sections. No synthetic data, statistical outputs, or unverified bibliographic references were "
            r"generated by AI. (3) \textbf{Human Verification and Accountability:} Every public dataset "
            r"download, MD5/SHA256 checksum, bioinformatic and statistical execution, numerical value, figure, "
            r"and Crossref/EuropePMC bibliographic DOI record was independently audited and verified by the "
            r"human authors, who assume full responsibility for the integrity, accuracy, and originality of "
            r"the manuscript."
        )
    else:
        banner_comment = (
            "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%\n"
            "% Official GigaScience (Oxford University Press) LaTeX Submission\n"
            "% Built deterministically via scripts/11_build_gigascience_latex.py\n"
            "%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%"
        )
        journal_block = r"""\journal{gigascience}
\papercat{Research}"""
        preview_toggle_default = r"\usepreviewfigstrue"
        preprint_header_patch = ""
        data_avail_target = r"and prepared for \textit{Giga}DB archival cross-linking."
        abbreviations_tex = (
            r"ALDEx2: ANOVA-Like Differential Expression tool version 2; ANCOM-BC2: Analysis of Compositions "
            r"of Microbiomes with Bias Correction 2; ASD: autism spectrum disorder; ASV: amplicon sequence "
            r"variant; BH-FDR: Benjamini--Hochberg false discovery rate; BMI: body mass index; CLR: centered "
            r"log-ratio; DAA: differential abundance analysis; ENA: European Nucleotide Archive; FAIR: Findable, "
            r"Accessible, Interoperable, and Reusable; FWL: Frisch--Waugh--Lovell; GTDB: Genome Taxonomy "
            r"Database; LFC: log2 fold change; LLM: large language model; MIxS: Minimum Information about any "
            r"(x) Sequence; NT: neurotypical; OTU: operational taxonomic unit; OUP: Oxford University Press; "
            r"PERMANOVA: permutational multivariate analysis of variance; PERMDISP: permutational analysis of "
            r"multivariate dispersions; QC: quality control; REML: restricted maximum likelihood; RRMS: "
            r"relapsing-remitting multiple sclerosis; RSS: resident set size; sOTU: sub-operational taxonomic "
            r"unit; SRA: Sequence Read Archive; TSS: total-sum scaling; VIF: variance inflation factor."
        )
        ai_disclosure_tex = (
            r"In compliance with Oxford University Press (OUP) and \textit{GigaScience} editorial policies on "
            r"Generative AI and AI-Assisted Technologies, the authors provide the following three-point "
            r"disclosure: (1) \textbf{Model and Tool Identification:} The authors utilized the Google "
            r"Antigravity agentic integrated development environment powered by Google Gemini large language "
            r"models during November--December 2026. (2) \textbf{Scope and Sections of Use:} Assistance was "
            r"restricted to Python, R, and \LaTeX{} pipeline script implementation (\texttt{Methods} and "
            r"supporting source code), automated unit-test suite generation, and English prose polishing and "
            r"structural formatting across the \texttt{Abstract}, \texttt{Background}, \texttt{Data Description}, "
            r"\texttt{Analyses}, \texttt{Discussion}, \texttt{Potential implications}, and \texttt{Methods} "
            r"sections. No synthetic data, statistical outputs, or unverified bibliographic references were "
            r"generated by AI. (3) \textbf{Human Verification and Accountability:} Every public dataset "
            r"download, MD5/SHA256 checksum, bioinformatic and statistical execution, numerical value, figure, "
            r"and Crossref/EuropePMC bibliographic DOI record was independently audited and verified by the "
            r"human authors, who assume full responsibility for the integrity, accuracy, and originality of "
            r"the manuscript."
        )

    tex = rf"""{banner_comment}

\documentclass[a4paper,num-refs]{{oup-contemporary}}

{journal_block}

\usepackage{{graphicx}}
\usepackage{{microtype}}
\usepackage{{siunitx}}
\usepackage{{amsmath,amssymb}}
\usepackage{{makecell}}
\renewcommand\cellalign{{tl}}
\setlength{{\floatsep}}{{14pt}}
\setlength{{\textfloatsep}}{{14pt}}
\setlength{{\dblfloatsep}}{{14pt}}
\setlength{{\dbltextfloatsep}}{{14pt}}
\setcounter{{dbltopnumber}}{{1}}
\renewcommand{{\dbltopfraction}}{{0.68}}
\renewcommand{{\textfraction}}{{0.20}}
\renewcommand{{\floatpagefraction}}{{0.75}}
\renewcommand{{\dblfloatpagefraction}}{{0.75}}
\setlength{{\emergencystretch}}{{1.5em}}

% Structured full-width Box environment for operational protocol (Box 1)
\DeclareFloatingEnvironment[placement=t,fileext=lob,listname={{List of Boxes}},name=Box]{{protocolbox}}
\captionsetup*[protocolbox]{{font=tabcaptionfont,labelfont={{bf}},labelsep=period,skip=6pt}}

% Allow clean line breaks after underscores in inline monospace identifiers and space semicolon-DOI refs
\DeclareRobustCommand{{\_}}{{\ifmmode\text{{\textunderscore}}\else\textunderscore\allowbreak\fi}}
\newcommand{{\urlprefix}}{{\unskip\space}}

% Remove Page 1 'Compiled on: \today.' date, use plural 'authors', and place each affiliation on its own line
% without modifying SHA256-locked oup-contemporary.cls.
\makeatletter
\renewcommand\AB@affilsepx{{\par}}
\if@twocolumn
  \RenewEnviron{{frontmatter}}
  {{\twocolumn[%
      \BODY%
      \vspace*{{\dimexpr 16pt-3pt-1em\relax}}
      {{\noindent\color{{jcolour!40}}\rule{{\hsize+4pc+6.64pt}}{{3pt}}}}\par
      \vspace*{{\dimexpr 23pt-1em\relax}}]%
    \begin{{figure*}}[b!]
      \fontsize{{6.5pt}}{{9.5pt}}\selectfont%
      \hrule%
      \vspace{{\dimexpr 14pt-6.5pt\relax}}%
      Draft manuscript prepared by the authors.\par
    \end{{figure*}}
  }}
\else
  \RenewEnviron{{frontmatter}}{{%
      \BODY%
      \vspace*{{\dimexpr 16pt-3pt-1em\relax}}
      {{\noindent\color{{jcolour!40}}\rule{{\hsize+4pc+6.64pt}}{{3pt}}}}\par
      \vspace*{{\dimexpr 23pt-1em\relax}}%
    \begin{{figure*}}[b!]
      \fontsize{{6.5pt}}{{9.5pt}}\selectfont%
      \hrule%
      \vspace{{\dimexpr 14pt-6.5pt\relax}}%
      Draft manuscript prepared by the authors.\par
    \end{{figure*}}
  }}
\fi
\makeatother

% One-line toggle between lightweight Overleaf preview figures (figures_preview/*.jpg, <=1600px, <=400KB)
% and full-resolution top-level vector PDFs (*.pdf) for journal / archival compilation:
\newif\ifusepreviewfigs
{preview_toggle_default}
\ifusepreviewfigs
  \graphicspath{{{{figures_preview/}}}}
  \DeclareGraphicsExtensions{{.jpg,.png,.pdf}}
\else
  \graphicspath{{{{./}}}}
  \DeclareGraphicsExtensions{{.pdf,.png,.jpg}}
\fi
{preprint_header_patch}

\title{{Hidden Sequence-Level Batches and Analytical Multiverse Variability Jointly Govern Reproducibility in Public 16S rRNA Microbiome Studies: A Repository Audit and 1,440-Specification Benchmark}}

\author[1]{{Sora Kato}}
\author[2,\authfn{{1}}]{{Shoji Nishimura}}
\affil[1]{{Graduate School of Human Sciences, Waseda University, 2-579-15 Mikajima, Tokorozawa, Saitama 359-1192, Japan}}
\affil[2]{{Faculty of Human Sciences, Waseda University, 2-579-15 Mikajima, Tokorozawa, Saitama 359-1192, Japan}}

\authnote{{\authfn{{1}}Correspondence: Shoji Nishimura (\texttt{{kickaha@waseda.jp}}); ORCID: Sora Kato (\url{{https://orcid.org/0009-0006-7824-3266}}), Shoji Nishimura (\url{{https://orcid.org/0000-0001-5975-2002}})}}

\runningauthor{{Kato and Nishimura}}

\jvolume{{00}}
\jnumber{{0}}
\jyear{{2026}}

\begin{{document}}

\begin{{frontmatter}}
\maketitle
\begin{{abstract}}
{abstract_tex}
\end{{abstract}}

\begin{{keywords}}
16S rRNA amplicon sequencing; microbiome metadata quality; Minimum Information about any (x) Sequence; hidden batch effects; multiverse analysis; differential abundance analysis; variance partitioning
\end{{keywords}}
\end{{frontmatter}}

\begin{{keypoints*}}
\begin{{itemize}}
\item Direct parsing of 400 native BioSample XMLs alongside 8,783 ENA amplicon records shows that canonical MIxS \texttt{{host\_disease}} tags appear in only 1.0\% of human records (2.17\% BioProject-weighted across 92 studies), while 27.0\% bury clinical labels in custom keys/titles and 72.0\% omit them completely.
\item Sequence forensics in autism cohort \texttt{{PRJNA642975}} uncovered a two-layer batch (82.2\% of cases at 184--190 bp vs. 100.0\% of controls at 250 bp, plus a 2018-vs.-2019 wave); full \texttt{{M2}} control and 250 bp restriction ($n = 49$; \texttt{{betadisper}} $p = 0.824$) both abolished \textit{{Bacteroides}} depletion (96.7\% to 0.0\%) and reversed \textit{{Akkermansia}} to depletion, while 2019-only contrasts ($n = 16$) isolated 24.08\%--37.39\% read-length variance.
\item Three-block orthogonal sum-of-squares decomposition (native $\log_2\text{{FC}}$ and rank-$\eta^2$) reveals context-dependent regime inversion: multivariable DAA choice leads uniform cohorts (33.99\%; 34.86\% rank-$\eta^2$; categorical year 20.97\%), whereas metadata/batch curation dominates sequence-compromised archives (43.72\%; 43.41\% rank-$\eta^2$) and QIIME 2 versioning adds 0.00\%, motivating our four-stage curation and 8--16-specification minimal multiverse protocol.
\end{{itemize}}
\end{{keypoints*}}

\section{{Background}}
\label{{sec:background}}

{bg_tex}

\section{{Data Description}}
\label{{sec:datadescription}}

{data_desc_tex}

\section{{Analyses}}
\label{{sec:analyses}}

{analyses_tex}

\section{{Discussion}}
\label{{sec:discussion}}

{disc_tex}

\section{{Potential implications}}
\label{{sec:implications}}

{potential_imp_tex}

\section{{Methods}}
\label{{sec:methods}}

{methods_tex}

\section{{Availability of source code and requirements}}
\label{{sec:sourcecode}}

\begin{{itemize}}
\item Project name: Microbiome Metadata Audit and 1,440-Specification Multiverse Benchmark
\item Project home page: \url{{https://github.com/hakubishin014/microbiome-multiverse-audit}}
\item Archived version (DOI): \url{{https://doi.org/10.5281/zenodo.25087010}}
\item Operating system(s): macOS (\texttt{{arm64}} and \texttt{{x86\_64}} via Rosetta 2) and Linux (including Google Colaboratory)
\item Programming language: Python (\texttt{{v3.9}}--\texttt{{v3.12}}), R (\texttt{{v4.4}}), and POSIX Bash
\item Other requirements: \texttt{{micromamba}} or \texttt{{conda}} with locked environment manifests (\texttt{{QIIME 2 2026.10}}, \texttt{{QIIME 2 2024.5}}, \texttt{{ALDEx2 v1.38.0}}, \texttt{{ANCOMBC v2.8.0}}, \texttt{{DESeq2 v1.46.0}}, \texttt{{vegan v2.7-5}}, \texttt{{lme4 v2.0-6}})
\item License: MIT License
\item Any restrictions to use by non-academics: None
\end{{itemize}}

\section{{Data availability}}
\label{{sec:dataavail}}

The data sets supporting the results of this article---including the 8,783-BioSample Tier 1 metadata audit tables, BioProject cluster-sensitivity ledger (\texttt{{tier1\_cluster\_sensitivity.json}}), temporal stratification ledger (\texttt{{tier1\_temporal\_stratification.json}}, \texttt{{tier1\_temporal\_stratification.csv}}), 400-sample native BioSample XML audit ledger, curated Tier 2 \texttt{{M0}}/\texttt{{M1}}/\texttt{{M2}} metadata files, 48 exported primary genus and ASV matrices, 1,440 multivariable differential abundance outputs, 720 PERMANOVA models, 336 PERMDISP (\texttt{{betadisper}}) evaluations, taxon-dropout and REML singularity diagnostics (\texttt{{taxon\_dropout\_audit.csv}}, \texttt{{reml\_singularity\_diagnostic.json}}), compound-batch and complete-case sensitivity outputs, Google Colab notebooks, and cryptographic SHA256 checksums (\texttt{{REPRODUCIBILITY.md}} and \texttt{{CHECKSUMS.sha256}})---are available in the Zenodo repository (\url{{https://doi.org/10.5281/zenodo.25087010}}) {data_avail_target} Raw 16S rRNA amplicon sequencing reads reanalyzed in Tier 2 are publicly available in the European Nucleotide Archive and NCBI Sequence Read Archive under BioProject accessions \texttt{{PRJEB34168}} (\texttt{{ERP117035}}) and \texttt{{PRJNA642975}} (\texttt{{SRP269299}}).

\section{{Declarations}}
\label{{sec:declarations}}

\subsection{{List of abbreviations}}
{abbreviations_tex}

\subsection{{Ethical Approval}}
Not applicable. This study reanalyzed publicly archived, de-identified sequencing reads and sample metadata from ENA and NCBI BioSample.

\subsection{{Consent for publication}}
Not applicable.

\subsection{{Competing Interests}}
The authors declare that they have no competing interests.

\subsection{{Funding}}
This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.

\subsection{{Author's Contributions}}
Following the CRediT (Contributor Roles Taxonomy) standard: \textbf{{S.K.}} (Sora Kato): Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing -- original draft, Writing -- review \& editing, Visualization, Project administration. \textbf{{S.N.}} (Shoji Nishimura): Conceptualization, Supervision, Project administration, Writing -- review \& editing. All authors read and approved the final manuscript.

\subsection{{Declaration of Generative AI and AI-Assisted Technologies}}
{ai_disclosure_tex}

\section{{Acknowledgements}}
Not applicable.

\bibliography{{paper-refs}}

\end{{document}}
"""
    return tex


def build_gigascience_main_tex() -> str:
    return _build_document_tex(preprint=False)


def build_preprint_tex() -> str:
    return _build_document_tex(preprint=True)


def generate_preview_figures(max_px: int = 1600, jpeg_quality: int = 85) -> int:
    """Create lightweight Overleaf preview JPEGs (<=1600px, <=400KB) from 300 DPI PNGs."""
    PREVIEW_DIR.mkdir(parents=True, exist_ok=True)
    count = 0
    for stem in FIG_META:
        src_png = FIG_SRC_DIR / f"{stem}.png"
        dst_jpg = PREVIEW_DIR / f"{stem}.jpg"
        if not src_png.exists():
            raise FileNotFoundError(f"Missing source figure PNG: {src_png}")
        subprocess.run(
            [
                "sips",
                "-s",
                "format",
                "jpeg",
                "-s",
                "formatOptions",
                str(jpeg_quality),
                "-Z",
                str(max_px),
                str(src_png),
                "--out",
                str(dst_jpg),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        count += 1
    return count


def package_overleaf_zip() -> int:
    OUT_ZIP.parent.mkdir(parents=True, exist_ok=True)
    bundle_files = [
        "main.tex",
        "paper-refs.bib",
        "oup-contemporary.cls",
        "vancouver-authoryear.bst",
        "gigascience-logo.pdf",
        "oup.pdf",
        "example-grid-100x100pt.png",
    ]
    for stem in FIG_META:
        bundle_files.append(f"{stem}.pdf")
        bundle_files.append(f"figures_preview/{stem}.jpg")

    with zipfile.ZipFile(OUT_ZIP, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for fn in bundle_files:
            src = TPL_DIR / fn
            if not src.exists():
                raise FileNotFoundError(f"Missing required template asset for ZIP: {src}")
            zf.write(src, arcname=fn)
    return len(bundle_files)


def main() -> None:
    # Sync paper-refs.bib, top-level vector figure PDFs, and lightweight Overleaf preview JPEGs
    shutil.copy2(BIB_SRC, TPL_DIR / "paper-refs.bib")
    for stem in FIG_META:
        shutil.copy2(FIG_SRC_DIR / f"{stem}.pdf", TPL_DIR / f"{stem}.pdf")
    n_prev = generate_preview_figures(max_px=1600, jpeg_quality=85)

    # 1. Official GigaScience main.tex
    tex = build_gigascience_main_tex()
    main_tex_path = TPL_DIR / "main.tex"
    main_tex_path.write_text(tex, encoding="utf-8")

    # 2. Neutral Preprint edition (preprint.tex)
    pre_tex = build_preprint_tex()
    preprint_tex_path = TPL_DIR / "preprint.tex"
    preprint_tex_path.write_text(pre_tex, encoding="utf-8")
    PREPRINT_SUB_DIR.mkdir(parents=True, exist_ok=True)
    shutil.copy2(preprint_tex_path, PREPRINT_SUB_DIR / "preprint.tex")

    # 3. Overleaf ZIP bundle
    n_zipped = package_overleaf_zip()
    zip_mb = OUT_ZIP.stat().st_size / (1024 * 1024)
    print(f"[GIGASCIENCE LATEX] Wrote {len(tex.splitlines())} lines -> {main_tex_path}")
    print(f"[PREPRINT LATEX]    Wrote {len(pre_tex.splitlines())} lines -> {preprint_tex_path}")
    print(f"[PREVIEW FIGURES]   Generated {n_prev} lightweight JPEGs -> {PREVIEW_DIR}")
    print(f"[OVERLEAF / EM ZIP] Packaged {n_zipped} files ({zip_mb:.2f} MB) -> {OUT_ZIP}")


if __name__ == "__main__":
    main()
