"""Compile Nirsevimab_Infant_Safety_Reporting_Preprint.md into a typeset 300-DPI preprint PDF via Chrome headless.

Uses Nirsevimab_Infant_Safety_Reporting_Preprint.md as the single source of truth for all
embedded figure links and figure captions (no duplicated caption text in this script).
"""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "Nirsevimab_Infant_Safety_Reporting_Preprint.md"
PDF_PATH = BASE_DIR / "Nirsevimab_Infant_Safety_Reporting_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "nirsevimab_manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

# Full-width height ceilings (all 4 figures remain width-limited at ~7.34 in so printed labels >= 5.6 pt)
FIGURE_MAX_HEIGHT_IN = {
    "figures/fig1_age_completeness_architecture.png": 5.55,
    "figures/fig2_us_nonus_channel_split.png": 5.65,
    "figures/fig3_hypersensitivity_ascertainment.png": 4.25,
    "figures/fig4_sensitivity_cohort_filtering.png": 4.60,
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def promote_markdown_figures(html: str) -> str:
    """Convert Markdown `![Figure X](figures/...)` + following `**Figure X.** ...` paragraph into `<figure>` blocks."""
    pat = re.compile(
        r'<p><img alt="([^"]+)" src="(figures/[^"]+\.png)"\s*/?></p>\s*<p>(<strong>Figure \d+\.</strong>.*?)</p>',
        re.DOTALL,
    )
    found = 0

    def repl(m: re.Match[str]) -> str:
        nonlocal found
        found += 1
        alt_txt, rel_path, cap_html = m.group(1), m.group(2), m.group(3)
        max_h = FIGURE_MAX_HEIGHT_IN.get(rel_path, 4.60)
        return (
            f'<figure class="pub-fig">\n'
            f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h}in;" alt="{alt_txt}" />\n'
            f'  <figcaption>{cap_html}</figcaption>\n'
            f'</figure>\n'
        )

    out = pat.sub(repl, html)
    assert found == 4, f"Expected 4 embedded Markdown figures with captions, matched {found}"
    return out


def postprocess_html(html: str) -> str:
    # Tag Page 1 metadata header paragraph
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)

    # Tag numbered table titles & keep Tables 2, 3, and 4 cleanly intact on single pages (zero 1-2 row stubs)
    html = re.sub(
        r"<p>(<strong>Table (\d+)\.)",
        lambda m: f'<p class="table-title tbl-title-{m.group(2)}">{m.group(1)}',
        html,
    )
    html = re.sub(r"<p><em>(Note:|†|\*Tier)", r'<p class="table-footnote"><em>\1', html)

    idx = [0]

    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Keep short inline prose <code> pills non-wrapping; allow clean wrapping inside tables
    def wrap_short_code(m: re.Match[str]) -> str:
        inner = m.group(1)
        if len(inner) <= 22 and " " not in inner.replace("\u00a0", ""):
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)

    # Globally guard CIs (incl. infinity bounds) and scientific notation (incl. Unicode superscripts) against wrapping
    html = re.sub(r"(\d+\.\d+–(?:\d+\.\d+|∞)%?)", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"(\d+\.\d+\s*×\s*10[⁻−]?[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"(&lt;\s*10[⁻−]?[0-9⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"(\b20\d{2}Q\d–20\d{2}Q\d\b)", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"(\b\d+\s*d–\d+\s*m\b)", r'<span class="ci-nowrap">\1</span>', html)
    # Tag References list so individual citations never split mid-DOI across pages
    html = re.sub(r"(<h2>References</h2>\s*)<ol>", r'\1<ol class="refs">', html, count=1)

    return html


CSS = """
@page {
  size: letter;
  margin: 0.48in 0.50in 0.52in 0.50in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.42pt;
  line-height: 1.315;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.4pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 6.0pt 0;
  padding-bottom: 5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.1pt;
  color: #0f172a;
  margin: 8.5pt 0 3.6pt 0;
  padding-bottom: 2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 8.95pt;
  color: #1e3a8a;
  margin: 6.5pt 0 2.5pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 4.0pt 0; text-align: justify; hyphens: none; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.36; font-size: 8.05pt; }
p.table-title { margin: 7.0pt 0 2.4pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; font-size: 8.1pt; }
p.tbl-title-2, p.tbl-title-3 { break-before: page; page-break-before: always; margin-top: 0; }
p.table-footnote { font-size: 6.85pt; line-height: 1.25; color: #334155; text-align: left; hyphens: none; margin: -4pt 0 6.5pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 5.5pt 0; }
ul, ol { margin: 2.0pt 0 4.5pt 0; padding-left: 15pt; }
li { margin-bottom: 1.8pt; text-align: left; }
ol.refs li { break-inside: avoid; page-break-inside: avoid; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.2pt;
  background: #f1f5f9;
  padding: 0.2pt 1.4pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap { white-space: nowrap; overflow-wrap: normal; hyphens: none; }
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; }

table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 3.2pt 0 7.0pt 0;
  font-size: 6.45pt;
  line-height: 1.21;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.6pt 2.8pt;
  border-top: 1.15pt solid #334155;
  border-bottom: 0.85pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl td {
  padding: 2.1pt 2.8pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl code, table.tbl code.nowrap { font-size: 5.9pt; padding: 0.12pt 1.0pt; white-space: normal; overflow-wrap: break-word; hyphens: none; }
table.tbl span.ci-nowrap, table.tbl span.ci-nowrap code { white-space: nowrap; overflow-wrap: normal; }

/* Table 1: 5 columns */
table.tbl-1 th:nth-child(1) { width: 12.5%; }
table.tbl-1 th:nth-child(2) { width: 23.0%; }
table.tbl-1 th:nth-child(3) { width: 18.5%; text-align: right; }
table.tbl-1 td:nth-child(3) { text-align: right; }
table.tbl-1 th:nth-child(4) { width: 13.5%; text-align: right; }
table.tbl-1 td:nth-child(4) { text-align: right; }
table.tbl-1 th:nth-child(5) { width: 32.5%; }

/* Table 2: 7 columns */
table.tbl-2 { font-size: 5.90pt; line-height: 1.16; }
table.tbl-2 th, table.tbl-2 td { padding: 1.70pt 2.1pt; }
table.tbl-2 th:nth-child(1) { width: 20.2%; }
table.tbl-2 th:nth-child(2) { width: 5.0%; text-align: right; }
table.tbl-2 td:nth-child(2) { text-align: right; white-space: nowrap; }
table.tbl-2 th:nth-child(3) { width: 16.3%; text-align: right; }
table.tbl-2 td:nth-child(3) { text-align: right; }
table.tbl-2 th:nth-child(4) { width: 9.7%; text-align: right; }
table.tbl-2 td:nth-child(4) { text-align: right; white-space: nowrap; }
table.tbl-2 th:nth-child(5) { width: 16.0%; text-align: right; }
table.tbl-2 td:nth-child(5) { text-align: right; }
table.tbl-2 th:nth-child(6) { width: 8.0%; text-align: right; padding-right: 5.0pt; }
table.tbl-2 td:nth-child(6) { text-align: right; white-space: nowrap; padding-right: 5.0pt; }
table.tbl-2 th:nth-child(7) { width: 24.8%; padding-left: 4.5pt; }
table.tbl-2 td:nth-child(7) { padding-left: 4.5pt; }

/* Table 3: 4 columns */
table.tbl-3 { font-size: 5.95pt; line-height: 1.15; }
table.tbl-3 th, table.tbl-3 td { padding: 1.50pt 2.4pt; }
table.tbl-3 th:nth-child(1) { width: 31.0%; }
table.tbl-3 th:nth-child(2) { width: 20.5%; text-align: right; }
table.tbl-3 td:nth-child(2) { text-align: right; }
table.tbl-3 th:nth-child(3) { width: 20.5%; text-align: right; }
table.tbl-3 td:nth-child(3) { text-align: right; }
table.tbl-3 th:nth-child(4) { width: 28.0%; }

/* Table 4: 9 columns (compact padding so all 24 rows + footnote stay intact on 1 page with Fig 3) */
table.tbl-4 { font-size: 5.55pt; line-height: 1.13; }
table.tbl-4 th, table.tbl-4 td { padding: 1.35pt 1.8pt; }
table.tbl-4 code, table.tbl-4 code.nowrap { font-size: 5.35pt; }
table.tbl-4 th:nth-child(1) { width: 20.5%; }
table.tbl-4 th:nth-child(2) { width: 5.0%; text-align: right; }
table.tbl-4 td:nth-child(2) { text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(3) { width: 16.5%; text-align: right; }
table.tbl-4 td:nth-child(3) { text-align: right; }
table.tbl-4 th:nth-child(4) { width: 5.5%; text-align: right; }
table.tbl-4 td:nth-child(4) { text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(5) { width: 7.5%; text-align: right; }
table.tbl-4 td:nth-child(5) { text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(6) { width: 7.0%; text-align: right; }
table.tbl-4 td:nth-child(6) { text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(7) { width: 5.5%; text-align: right; }
table.tbl-4 td:nth-child(7) { text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(8) { width: 10.0%; text-align: right; }
table.tbl-4 td:nth-child(8) { text-align: right; white-space: nowrap; }
table.tbl-4 th:nth-child(9) { width: 22.5%; }

figure.pub-fig {
  margin: 5.0pt 0 7.0pt 0;
  padding: 4pt 5pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { width: 100%; max-width: 100%; height: auto; object-fit: contain; display: block; margin: 0 auto 3.2pt auto; }
figure.pub-fig figcaption { font-size: 7.0pt; line-height: 1.28; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = promote_markdown_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f"<title>Nirsevimab Infant Safety Reporting Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(),
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Compiled PDF: {PDF_PATH.name} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
