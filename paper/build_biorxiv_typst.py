#!/usr/bin/env python3
"""
Deterministic bioRxiv Preprint Typst + PDF Builder for CLARIS.
Converts PAPER.md -> paper/claris_biorxiv.typ -> paper/CLARIS_bioRxiv_Preprint.pdf
"""

import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAPER_MD = os.path.join(ROOT, "PAPER.md")
OUT_DIR = os.path.join(ROOT, "paper")
os.makedirs(OUT_DIR, exist_ok=True)

PANDOC = shutil.which("pandoc") or "/opt/homebrew/bin/pandoc"
TYPST = shutil.which("typst") or "/opt/homebrew/bin/typst"


def pandoc_to_typst(md_text: str) -> str:
    p = subprocess.run(
        [
            PANDOC,
            "--from=markdown+lists_without_preceding_blankline+tex_math_dollars+pipe_tables+backtick_code_blocks",
            "--to=typst",
            "--wrap=none",
        ],
        input=md_text,
        text=True,
        capture_output=True,
        check=True,
    )
    return p.stdout


UNIFORM_TABLE_FONT_SIZE = "7.2pt"


def choose_table_spec(table_block: str, ncols: int) -> str:
    """Return optimal fractional column widths; all tables share UNIFORM_TABLE_FONT_SIZE."""
    if ncols == 2 and "Symbol" in table_block and "Meaning" in table_block:
        return "(1.15fr, 4.35fr)"
    if ncols == 4 and "Reduction Factor" in table_block:
        return "(1.25fr, 1.55fr, 1.85fr, 0.90fr)"
    if ncols == 9 and "Rare Pop F1" in table_block:
        return "(2.55fr, 0.60fr, 0.92fr, 0.98fr, 0.92fr, 0.86fr, 0.78fr, 0.86fr, 0.74fr)"
    if ncols == 9 and "Induced 1" in table_block and "Gene Gating Rule" in table_block:
        return "(0.74fr, 1.32fr, 0.70fr, 0.74fr, 0.66fr, 0.94fr, 1.50fr, 1.92fr, 1.34fr)"
    if ncols == 10 and "PCA + KMeans" in table_block:
        return "(1.55fr, 0.98fr, 0.98fr, 0.98fr, 0.98fr, 1.06fr, 1.06fr, 1.06fr, 1.00fr, 1.00fr)"
    if ncols == 12 and "ARI Mean Rank" in table_block:
        return "(1.85fr, 1.02fr, 1.06fr, 0.86fr, 0.78fr, 0.84fr, 1.06fr, 0.86fr, 0.90fr, 0.84fr, 0.86fr, 0.84fr)"
    if ncols == 7 and "Triage AUROC" in table_block:
        return "(1.22fr, 1.36fr, 1.02fr, 1.05fr, 1.05fr, 0.95fr, 2.30fr)"
    if ncols == 8 and "Stage1-HDBSCAN" in table_block:
        return "(1.30fr, 1.00fr, 1.00fr, 1.10fr, 1.08fr, 1.08fr, 1.36fr, 1.10fr)"
    if ncols == 7 and "Empirical Regime Verdict" in table_block:
        return "(1.55fr, 0.82fr, 0.82fr, 1.02fr, 1.05fr, 0.78fr, 2.35fr)"
    if ncols == 8 and "CLARIS-Zoom (Lumbermark)" in table_block:
        return "(1.95fr, 0.86fr, 0.88fr, 0.92fr, 1.04fr, 1.04fr, 0.98fr, 1.12fr)"
    if ncols == 7 and "1-to-1 Accuracy" in table_block:
        return "(2.35fr, 0.78fr, 0.85fr, 0.85fr, 1.02fr, 0.92fr, 0.82fr)"
    if ncols == 5 and "Pure-C++" in table_block:
        return "(1.75fr, 1.10fr, 1.15fr, 1.15fr, 1.10fr)"
    if ncols == 8 and "PalmerPenguins" in table_block:
        return "(1.55fr, 0.85fr, 0.84fr, 0.86fr, 1.04fr, 0.96fr, 1.12fr, 0.96fr)"
    if ncols == 7 and "min_cluster_frac" in table_block:
        return "(1.08fr, 1.05fr, 0.82fr, 1.25fr, 1.18fr, 1.18fr, 1.18fr)"
    if ncols == 7 and "Bootstrap Replicates" in table_block:
        return "(0.95fr, 1.05fr, 1.05fr, 0.98fr, 1.18fr, 0.95fr, 1.05fr)"
    cols = ["1.9fr"] + ["1.0fr"] * (ncols - 1)
    return "(" + ", ".join(cols) + ")"


def upgrade_typst_tables_and_figures(typ: str) -> str:
    """Replace Pandoc's percentage table widths & style figures/captions cleanly."""
    # 1. Upgrade #table(columns: (...%), ...) blocks inside #figure(..., kind: table)
    tbl_re = re.compile(
        r"#figure\(\s*align\(center\)\[#table\(\s*columns:\s*\(([^\)]+)\),(.*?)\)\]\s*,\s*kind:\s*table\s*\)",
        re.DOTALL,
    )

    def repl_tbl(m):
        raw_cols = [c.strip() for c in m.group(1).split(",") if c.strip()]
        ncols = len(raw_cols)
        rest = m.group(2)
        # Remove pandoc's single `table.hline(),` so our clean global booktabs strokes handle rules cleanly
        rest_clean = rest.replace("table.hline(),", "")
        col_spec = choose_table_spec(rest_clean, ncols)
        # Long tables (>= 8 body rows, with repeating table.header) may break across pages to avoid large page-bottom gaps
        n_rows = len(re.findall(r"^\s*\[", rest_clean, flags=re.MULTILINE))
        breakable = "true" if n_rows >= 9 else "false"
        return (
            f"\n#block(breakable: {breakable}, width: 100%, above: 8pt, below: 8pt)[\n"
            f'  #set text(font: "Helvetica Neue", size: {UNIFORM_TABLE_FONT_SIZE}, hyphenate: false)\n'
            f"  #table(\n    columns: {col_spec},{rest_clean})\n"
            "]\n"
        )

    typ = tbl_re.sub(repl_tbl, typ)

    # 2. Upgrade image figures: bold "Figure X:" / "Architecture Overview:", clean width & caption block
    fig_re = re.compile(
        r'#figure\(image\("([^"]+)"(?:,\s*alt:\s*"(?:\\.|[^"\\])*")?\),\s*caption:\s*\[(.*?)\]\s*\)',
        re.DOTALL,
    )

    def repl_fig(m):
        img_path = m.group(1).strip()
        if not img_path.startswith("/"):
            img_path = "/" + img_path.lstrip("/")
        cap = m.group(2).strip()
        cap = re.sub(
            r"^(Figure\s+\d+:|Architecture Overview:)",
            r"#strong[\1]",
            cap,
        )
        width = "80%" if "fig0_architecture" in img_path else "98%"
        placement_line = "  placement: auto,\n" if "fig0_architecture" not in img_path else ""
        return (
            "\n#figure(\n"
            f"{placement_line}"
            f'  image("{img_path}", width: {width}),\n'
            "  caption: block(width: 97%, align(left)[\n"
            '    #set text(font: "Helvetica Neue", size: 8.1pt, fill: rgb("#334155"), hyphenate: false)\n'
            "    #set par(leading: 0.52em, justify: true)\n"
            f"    {cap}\n"
            "  ])\n"
            ")\n"
        )

    typ = fig_re.sub(repl_fig, typ)

    # 3. Remove Pandoc's horizontal rules (#divider() / #horizontalrule), keep $k$NN and hyphen-math compounds unbroken,
    #    and tighten |...| / ||...|| math delimiters, thousands commas, unit spacing, QED square, and em-dash linebreaks
    typ = typ.replace("#horizontalrule", "").replace("#divider()", "").replace("$k$NN", "#box[$k$NN]")
    typ = re.sub(r"\\\|\s+([^\|\$]+?)\s+\\\|", r"abs(\1)", typ)
    typ = re.sub(r"bar\.v\.double\s+([^\|]+?)\s+bar\.v\.double", r"norm(\1)", typ)
    typ = typ.replace("square.stroked.tiny", "square.stroked")

    # Protect hyphenated math compounds (Auto-$K$, Fixed-$K$, unknown-$K$, rank-$d$, $d$-dimensional) from breaking
    typ = re.sub(r"([A-Za-z0-9]+-\$[^$\n]+\$)", r"#box[\1]", typ)
    typ = re.sub(r"(\$[^$\n]+\$-[A-Za-z0-9]+)", r"#box[\1]", typ)

    # Fix math-mode thousands commas (e.g. 2\,004 -> "2,004") and extra-wide math unit spacing
    typ = re.sub(
        r"\b(\d{1,3}(?:\\,\d{3})+)\b",
        lambda m: '"' + m.group(1).replace(r"\,", ",") + '"',
        typ,
    )
    typ = re.sub(r'upright\("\s+(GiB|PB|MB|KB|GB|s)"\)', r'thin upright("\1")', typ)
    typ = re.sub(r'\b(\d+(?:\.\d+)?)\s+upright\("(D|K|M)"\)', r'"\1\2"', typ)
    typ = re.sub(r'\b(\d+(?:\.\d+)?)\s+upright\("s"\)', r'\1 thin upright("s")', typ)
    typ = re.sub(r'\b(\d+)\s+upright\("–"\)\s*(\d+)\b', r'"\1–\2"', typ)

    # Fix Pandoc wrapping a newline inside #strong[...]: (e.g. "Wall-Clock Timing Note :")
    typ = re.sub(r"#strong\[([^\]]+?)\s*\n\s*\]:", r"#strong[\1]:", typ)

    # Prevent em-dashes from starting a new line
    typ = re.sub(r"(?<=[^\s\n-])---(?=[^\s-])", "\u2060---", typ)

    # Keep short lead-in lines ending with ":" sticky to their following list/table (e.g. "Why SWS(K) works:")
    typ = re.sub(
        r"^(Why\s+\$[^$\n]+\$\s+works:|Four domain-specific scientific findings emerge[^\n]+:|#strong\[Takeaways\]:)$",
        r"#block(sticky: true, below: 4pt)[\1]",
        typ,
        flags=re.MULTILINE,
    )

    # 4. Style blockquotes (#quote(block: true)[\n...\n]) as clean callout notes (anchor closing \n] so nested [...] stay intact!)
    typ = re.sub(
        r"#quote\(block:\s*true\)\[\n(.*?)\n\]",
        r'#block(fill: rgb("#F8FAFC"), stroke: (left: 2.5pt + rgb("#2563EB"), rest: 0.5pt + rgb("#E2E8F0")), inset: 9pt, radius: 3pt, width: 100%)[\n  #set text(size: 8.8pt, fill: rgb("#334155"))\n\1\n]',
        typ,
        flags=re.DOTALL,
    )

    return typ


def main():
    with open(PAPER_MD, "r", encoding="utf-8") as f:
        md = f.read()

    # Fix escaped pipe \| inside Markdown table math ($|\Delta K|$ written as $\|\Delta K\|$)
    md = md.replace(r"\|\Delta K\|", r"\lvert \Delta K \rvert")

    # Normalize LaTeX manual delimiter sizing (\!, \bigl, \bigr, \Bigl, \Bigr) to clean \left / \right / \lvert / \rvert
    # so Pandoc emits native Typst auto-scaled delimiters instead of `#h(-0.167em) #scale(...)[$\($]`
    md = md.replace(r"\!", "")
    md = md.replace(r"\bigl|", r"\lvert ").replace(r"\bigr|", r"\rvert ")
    md = md.replace(r"\Bigl|", r"\lvert ").replace(r"\Bigr|", r"\rvert ")
    md = re.sub(r"\\(?:bigl|Bigl|big|Big)\(", r"\\left(", md)
    md = re.sub(r"\\(?:bigr|Bigr|big|Big)\)", r"\\right)", md)
    md = re.sub(r"\\(?:bigl|Bigl|big|Big)\[", r"\\left[", md)
    md = re.sub(r"\\(?:bigr|Bigr|big|Big)\]", r"\\right]", md)
    md = md.replace(r",\; ", ", ")

    # Extract Abstract and Body starting at "## 1. Introduction"
    m_abs = re.search(r"## Abstract\s+(.*?)\n---\s*\n(?=## 1\. Introduction)", md, flags=re.DOTALL)
    if not m_abs:
        raise RuntimeError("Could not locate Abstract in PAPER.md")
    abstract_md = m_abs.group(1).strip()
    body_md = md[m_abs.end():]

    # Replace Mermaid diagram in Section 2 with 300-DPI fig0_architecture.png
    arch_md = (
        "![Architecture Overview: End-to-end CLARIS computational workflow. Stage 1 draws $B$ without-replacement "
        "bootstrap subsamples, projects each directly into $d = \\lceil \\log_2(D) \\rceil \\le 12$ dimensions across "
        "randomized geometries (`Euclidean`, `Manhattan`, `Cosine`, non-negative `TSSS`) via zero-Python manifold "
        "embedders (`UMAP`, pure-C++17 `PaCMAP`, `Lazy Diffusion Maps`, or `Hybrid`), and partitions replicates with a "
        "pluggable Stage-1 cutter (`Genie`, `Lumbermark`, `HDBSCAN`, or `Leiden`). Stage 2 maps the $N \\times B$ label "
        "table $T$ into a linear-memory $O(N \\cdot B \\cdot c)$ MCA consensus matrix $Z$ (Proposition 1), constructs the "
        "consensus manifold MST, selects $K^*$ via parameter-free Stability-Weighted Silhouette (`SWS`) + calibrated "
        "out-of-fold (`OOF`) XGBoost pruning, and outputs exact $O(N \\cdot B \\cdot K)$ leave-one-out (`LOO`) stability "
        "margins (Proposition 2), Contrastive Sibling TreeSHAP + cliff-audited IF-THEN biomarker gates, and a C++17 "
        "inductive manifold bridge.](figures/fig0_architecture.png)"
    )
    body_md, n_m = re.subn(r"```mermaid.*?```", lambda _: arch_md, body_md, count=1, flags=re.DOTALL)
    assert n_m == 1, f"Expected 1 mermaid replacement, got {n_m}"

    # Shift "## ..." -> "# ...", "### ..." -> "## ...", "#### ..." -> "### ..."
    # Keep explicit numbers ("1. Introduction", "2.1 ...", "Appendix A: ...", "A.1 ...") directly in headings
    # so cross-references in text match 100% verbatim without needing automatic counter tricks!
    shifted = []
    for ln in body_md.splitlines():
        if ln.startswith("#### "):
            shifted.append("=== " + ln[5:] if False else "### " + ln[5:])
        elif ln.startswith("### "):
            shifted.append("## " + ln[4:])
        elif ln.startswith("## "):
            shifted.append("# " + ln[3:])
        else:
            shifted.append(ln)
    body_md_shifted = "\n".join(shifted)

    abs_typ = pandoc_to_typst(abstract_md)
    abs_typ = abs_typ.replace("$k$NN", "#box[$k$NN]")
    abs_typ = re.sub(r"([A-Za-z0-9]+-\$[^$\n]+\$)", r"#box[\1]", abs_typ)
    abs_typ = re.sub(r"(\$[^$\n]+\$-[A-Za-z0-9]+)", r"#box[\1]", abs_typ)
    abs_typ = re.sub(
        r"\b(\d{1,3}(?:\\,\d{3})+)\b",
        lambda m: '"' + m.group(1).replace(r"\,", ",") + '"',
        abs_typ,
    )
    abs_typ = re.sub(r'upright\("\s+(GiB|PB|MB|KB|GB|s)"\)', r'thin upright("\1")', abs_typ)
    body_typ = upgrade_typst_tables_and_figures(pandoc_to_typst(body_md_shifted))

    # Add clean weak pagebreaks before Appendix A and A.4.2 so A.4.2 stays together with its table
    body_typ = body_typ.replace(
        "= Appendix A:",
        "#pagebreak(weak: true)\n= Appendix A:",
    )

    # Compact academic formatting for References list
    if "= References" in body_typ and "#pagebreak(weak: true)\n= Appendix A:" in body_typ:
        pre, rest = body_typ.split("= References", 1)
        refs_chunk, post = rest.split("#pagebreak(weak: true)\n= Appendix A:", 1)
        refs_chunk = re.sub(r"^\s*<references>\s*", "", refs_chunk)
        # Convert bullet list items "- Author..." in references into compact hanging-indent paragraphs!
        refs_typ = (
            "= References <references>\n"
            "#block[\n"
            "  #set text(size: 8.15pt)\n"
            "  #set list(marker: none, body-indent: 0pt, spacing: 0.42em)\n"
            "  #show list.item: it => par(hanging-indent: 1.4em, leading: 0.44em)[#it.body]\n"
            + refs_chunk
            + "\n]\n"
        )
        body_typ = pre + refs_typ + "#pagebreak(weak: true)\n= Appendix A:" + post

    # Let Appendix A flow directly after References (avoids a near-blank References spill page)
    body_typ = body_typ.replace("#pagebreak(weak: true)\n= Appendix A:", "#v(6pt)\n= Appendix A:")

    typst_header = r'''// CLARIS bioRxiv Preprint Manuscript (Typst 0.15)
#set document(
  title: "CLARIS: Consensus Linear-Memory Auto-K, Rule Induction, and Stability Triage on Multi-Metric ceil(log2(D)) Manifolds",
  author: "Gustavo Pereira",
)

#set page(
  paper: "a4",
  margin: (top: 2.0cm, bottom: 1.90cm, left: 1.48cm, right: 1.48cm),
  header: context {
    if counter(page).get().first() > 1 [
      #set text(font: "Helvetica Neue", size: 7.8pt, fill: rgb("#64748B"))
      #grid(
        columns: (1fr, auto),
        align: (left, right),
        [CLARIS: Consensus Linear-Memory Auto-$K$, Rule Induction, and Stability Triage],
        [Pereira (2026) · Preprint]
      )
      #v(-4pt)
      #line(length: 100%, stroke: 0.45pt + rgb("#CBD5E1"))
    ]
  },
  footer: context [
    #line(length: 100%, stroke: 0.4pt + rgb("#E2E8F0"))
    #v(2pt)
    #set text(font: "Helvetica Neue", size: 7.8pt, fill: rgb("#64748B"))
    #grid(
      columns: (1fr, auto),
      align: (left, right),
      [`claris v0.3.1` · #link("https://github.com/tanopereira/claris")[github.com/tanopereira/claris] · DOI: #link("https://doi.org/10.5281/zenodo.25393516")[10.5281/zenodo.25393516]],
      [Page #counter(page).display("1 of 1", both: true)]
    )
  ]
)

// Global body typography: zero word hyphenation across line breaks
#set text(font: "Libertinus Serif", size: 9.8pt, fill: rgb("#0F172A"), lang: "en", hyphenate: false)
#set par(justify: true, leading: 0.58em, spacing: 0.86em)
#set list(indent: 0.6em, body-indent: 0.45em, spacing: 0.60em)
#set enum(indent: 0.6em, body-indent: 0.45em, spacing: 0.60em)

// Never break inline mathematical formulas, C++17 tokens (including pure-C++), or hyphenated compound words across lines
#show math.equation.where(block: false): box
#show regex("(?:[A-Za-z0-9]+-)*C\+\+(?:17)?|[A-Za-z0-9]+-[A-Za-z0-9]+(?:-[A-Za-z0-9]+)*"): box

// Crisp monospace code styling (relative em sizing; keep short inline tokens unbroken in prose, breakable inside tables)
#show raw: set text(font: "DejaVu Sans Mono", size: 0.84em, fill: rgb("#0F172A"))
#show raw.where(block: false): it => {
  let h = highlight(
    fill: rgb("#F1F5F9"),
    radius: 2pt,
    top-edge: "ascender",
    bottom-edge: "descender",
    it
  )
  if it.text.len() <= 32 { box(h) } else { h }
}
#show raw.where(block: true): block.with(
  fill: rgb("#F8FAFC"),
  stroke: 0.6pt + rgb("#CBD5E1"),
  inset: 9pt,
  radius: 4pt,
  width: 100%,
)

// Hyperlinks
#show link: it => text(fill: rgb("#1D4ED8"), it)

// Headings (modern academic sans-serif hierarchy; sticky: true prevents bottom-of-page orphans)
#show heading: set block(sticky: true)
#show heading.where(level: 1): it => block(sticky: true, above: 16pt, below: 7pt)[
  #set text(font: "Helvetica Neue", size: 12.6pt, weight: "bold", fill: rgb("#1E3A8A"), hyphenate: false)
  #it.body
  #v(-5pt)
  #line(length: 100%, stroke: 0.5pt + rgb("#DBEAFE"))
]
#show heading.where(level: 2): it => block(sticky: true, above: 12pt, below: 5pt)[
  #set text(font: "Helvetica Neue", size: 10.5pt, weight: "bold", fill: rgb("#0F172A"), hyphenate: false)
  #it.body
]
#show heading.where(level: 3): it => block(sticky: true, above: 9pt, below: 4pt)[
  #set text(font: "Helvetica Neue", size: 9.3pt, weight: "bold", fill: rgb("#1E293B"), hyphenate: false)
  #it.body
]

// Figures (caption already carries "Figure N:")
#set figure(supplement: none, numbering: none, gap: 6pt)
#show figure: set block(above: 11pt, below: 12pt, breakable: false)

// Booktabs + subtle zebra striping for all tables (exact 7.2pt Helvetica Neue across all cells)
#show table: set par(justify: false, leading: 0.46em)
#show table: it => {
  show raw.where(block: false): r => text(font: "Helvetica Neue", size: 7.2pt, r.text)
  it
}
#set table(
  inset: (x: 3.5pt, y: 3.5pt),
  stroke: (x, y) => (
    top: if y == 0 { 1.0pt + rgb("#1E3A8A") } else if y == 1 { 0.65pt + rgb("#64748B") } else { 0pt },
    bottom: 0.35pt + rgb("#E2E8F0"),
    left: 0pt,
    right: 0pt,
  ),
  fill: (x, y) => if y == 0 {
    rgb("#EFF6FF")
  } else if calc.even(y) {
    rgb("#F8FAFC")
  } else {
    white
  },
)
#show table.cell.where(y: 0): set text(weight: "bold", fill: rgb("#1E3A8A"))

// --- Page 1 Preprint Masthead ---
#block(width: 100%, below: 8pt)[
  #set text(font: "Helvetica Neue", size: 8.0pt, weight: "bold", fill: rgb("#1E3A8A"))
  #grid(
    columns: (1fr, auto),
    align: (left, right),
    [PREPRINT · BIOINFORMATICS & COMPUTATIONAL BIOLOGY],
    [#text(weight: "regular", fill: rgb("#475569"))[`claris v0.3.1` · DOI: #link("https://doi.org/10.5281/zenodo.25393516")[10.5281/zenodo.25393516]]]
  )
  #v(-4pt)
  #line(length: 100%, stroke: 1.2pt + rgb("#1E3A8A"))
]

#block(width: 100%, below: 9pt)[
  #set text(font: "Helvetica Neue", size: 16.5pt, weight: "bold", fill: rgb("#0F172A"))
  #set par(leading: 0.42em, justify: false)
  CLARIS: Consensus Linear-Memory Auto-$K$, Rule Induction, and Stability Triage on Multi-Metric $ceil.l log_2(D) ceil.r$ Manifolds
]

#block(width: 100%, below: 10pt)[
  #set text(font: "Helvetica Neue")
  #text(size: 11.2pt, weight: "bold", fill: rgb("#0F172A"))[Gustavo Pereira] #h(5pt) #text(size: 8.6pt, fill: rgb("#475569"))[· ORCID: #link("https://orcid.org/0009-0007-5319-7504")[0009-0007-5319-7504]] \
  #v(-2pt)
  #text(size: 9.2pt, fill: rgb("#334155"))[Independent Researcher, Stockholm, Sweden · Correspondence: #link("mailto:tanopereira@gmail.com")[`tanopereira@gmail.com`]] \
  #v(1pt)
  #text(size: 7.7pt, fill: rgb("#475569"))[
    #box[*R/C++17 Package:* #link("https://github.com/tanopereira/claris")[github.com/tanopereira/claris]] #h(5pt) · #h(5pt)
    #box[*Interactive Demo:* #link("https://tanopereira.github.io/claris/")[tanopereira.github.io/claris]] #h(5pt) · #h(5pt)
    #box[*R-universe:* #link("https://tanopereira.r-universe.dev")[tanopereira.r-universe.dev]]
  ]
]

// --- Framed Abstract Box ---
#block(
  width: 100%,
  fill: rgb("#F8FAFC"),
  stroke: (left: 3pt + rgb("#1E3A8A"), rest: 0.6pt + rgb("#CBD5E1")),
  inset: (x: 11pt, y: 9pt),
  radius: 3pt,
  below: 12pt,
)[
  #text(font: "Helvetica Neue", size: 9.8pt, weight: "bold", fill: rgb("#1E3A8A"))[Abstract]
  #v(3pt)
  #set text(size: 8.95pt, fill: rgb("#1E293B"))
  #set par(leading: 0.52em, spacing: 0.72em)
''' + abs_typ + "\n]\n\n"

    full_typ = typst_header + body_typ + "\n"
    typ_path = os.path.join(OUT_DIR, "claris_biorxiv.typ")
    pdf_path = os.path.join(OUT_DIR, "CLARIS_bioRxiv_Preprint.pdf")

    with open(typ_path, "w", encoding="utf-8") as f:
        f.write(full_typ)
    print(f"Wrote Typst manuscript: {typ_path} ({len(full_typ):,} bytes)")

    res = subprocess.run(
        [TYPST, "compile", "--root", ROOT, typ_path, pdf_path],
        text=True,
        capture_output=True,
    )
    if res.returncode != 0:
        print("Typst compile failed:")
        print(res.stderr)
        sys.exit(1)
    if res.stderr.strip():
        print("Typst warnings:\n" + res.stderr)
    print(f"Compiled Typst bioRxiv PDF: {pdf_path} ({os.path.getsize(pdf_path):,} bytes)")


if __name__ == "__main__":
    main()
