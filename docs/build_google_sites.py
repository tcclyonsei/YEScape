"""Build self-contained, inlined HTML files for Google Sites embed.

In Google Sites, 'Embed Code' (< >) runs inside a sandboxed iframe.
Relative assets (style.css, docs.js, images, and links to other .html files)
fail unless they are completely inlined into a single self-contained HTML payload.

This script generates:
  1. docs/google_sites/1_overview.html
  2. docs/google_sites/2_installation.html
  3. docs/google_sites/3_user_guide.html
  4. docs/google_sites/4_api_reference.html
  5. docs/google_sites/5_examples.html (includes Periodic Solids & GitHub links)
  6. docs/google_sites/6_developer_guide.html
  7. docs/google_sites/all_in_one.html (all sections combined in one single page)
"""
from __future__ import annotations

import base64
import re
from pathlib import Path

DOCS_DIR = Path(__file__).resolve().parent
ASSETS_DIR = DOCS_DIR / "assets"
OUT_DIR = DOCS_DIR / "google_sites"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def get_base64_logo() -> str:
    thumb_path = ASSETS_DIR / "logo_thumb.png"
    if not thumb_path.exists():
        thumb_path = ASSETS_DIR / "logo_yescape.png"
    b64 = base64.b64encode(thumb_path.read_bytes()).decode("utf-8")
    return f"data:image/png;base64,{b64}"


def build_pages():
    css = (ASSETS_DIR / "style.css").read_text(encoding="utf-8")
    js = (ASSETS_DIR / "docs.js").read_text(encoding="utf-8")
    logo_b64 = get_base64_logo()

    # Extra CSS specific to Google Sites embed
    embed_css = f"""
{css}

/* Google Sites Embed Specific Overrides */
html, body {{
  background: var(--bg);
  overflow-x: hidden;
}}
.google-sites-bar {{
  display: flex;
  justify-content: flex-end;
  align-items: center;
  gap: 10px;
  padding: 8px 16px;
  background: transparent;
  border-bottom: 1px solid var(--border);
  margin-bottom: 16px;
}}
.nav-btn-embed {{
  background: var(--surface);
  color: var(--text);
  border: 1px solid var(--border);
  padding: 4px 10px;
  border-radius: 4px;
  font-size: 12px;
  cursor: pointer;
}}
.nav-btn-embed:hover {{
  border-color: var(--primary);
  color: var(--primary);
}}
"""

    pages = [
        ("index.html", "1_overview.html", "Overview"),
        ("installation.html", "2_installation.html", "Installation"),
        ("user-guide.html", "3_user_guide.html", "User Guide"),
        ("api-reference.html", "4_api_reference.html", "API Reference"),
        ("examples.html", "5_examples.html", "Examples & Solid Manuals"),
        ("developer-guide.html", "6_developer_guide.html", "Developer Guide"),
    ]

    for src_name, dst_name, title in pages:
        src_path = DOCS_DIR / src_name
        html = src_path.read_text(encoding="utf-8")

        # Replace image path with base64
        html = html.replace('src="assets/logo_yescape.png"', f'src="{logo_b64}"')
        html = html.replace('href="assets/logo_yescape.png"', f'href="{logo_b64}"')

        # Extract main content and right TOC
        main_match = re.search(r'(<main class="content-main" id="docMain">.*?</main>)', html, re.DOTALL)
        toc_match = re.search(r'(<aside class="toc-right">.*?</aside>)', html, re.DOTALL)

        main_content = main_match.group(1) if main_match else ""
        toc_content = toc_match.group(1) if toc_match else ""

        # Remove pager link if it points to local html
        # In Google Sites, navigation is handled by Google Sites tabs or internal anchors

        page_html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title} — YESCAPE Documentation</title>
<style>
{embed_css}
</style>
</head>
<body>

<div class="google-sites-bar">
  <span class="version-tag">YESCAPE v0.2.0</span>
  <button class="nav-btn-embed" id="themeBtn" type="button" onclick="toggleTheme()">Dark Mode</button>
  <a class="nav-btn-embed" href="https://github.com/Yonsei-Sien/dcdft_tutorial" target="_blank" rel="noopener">GitHub ↗</a>
</div>

<div class="doc-container">
  {main_content}
  {toc_content}
</div>

<script>
{js}
</script>
</body>
</html>
"""
        dst_path = OUT_DIR / dst_name
        dst_path.write_text(page_html, encoding="utf-8")
        print(f"Generated {dst_path}")

    # Now create the ALL-IN-ONE version
    build_all_in_one(embed_css, js, logo_b64)


def build_all_in_one(embed_css: str, js: str, logo_b64: str):
    """Combines all pages into a single full-length document for Google Sites."""
    section_files = [
        ("index.html", "doc-section"),
        ("installation.html", "doc-section"),
        ("user-guide.html", "doc-section"),
        ("api-reference.html", "doc-section"),
        ("examples.html", "doc-section"),
        ("developer-guide.html", "doc-section"),
    ]

    all_sections = []
    # Add hero banner first from index.html
    index_html = (DOCS_DIR / "index.html").read_text(encoding="utf-8")
    index_html = index_html.replace('src="assets/logo_yescape.png"', f'src="{logo_b64}"')
    hero_match = re.search(r'(<div class="doc-hero">.*?</div>\s*</div>)', index_html, re.DOTALL)
    if hero_match:
        all_sections.append(hero_match.group(1))

    for src_name, _ in section_files:
        raw = (DOCS_DIR / src_name).read_text(encoding="utf-8")
        raw = raw.replace('src="assets/logo_yescape.png"', f'src="{logo_b64}"')
        # Find all doc-sections
        secs = re.findall(r'(<section class="doc-section".*?</section>)', raw, re.DOTALL)
        # Also grab page header if not index
        if src_name != "index.html":
            ph = re.search(r'(<div class="page-header">.*?</div>)', raw, re.DOTALL)
            if ph:
                all_sections.append(ph.group(1))
        all_sections.extend(secs)

    full_body = "\n\n".join(all_sections)

    full_toc = """
<aside class="toc-right">
  <div class="toc-title">All Sections</div>
  <ul class="toc-list">
    <li><a href="#architecture">1. Core Subpackages</a></li>
    <li><a href="#standard-install">2. Installation</a></li>
    <li><a href="#guide-structure">3. User Guide</a></li>
    <li style="padding-left:10px"><a href="#guide-pyscf">3.1 PySCF &amp; KSPies</a></li>
    <li style="padding-left:10px"><a href="#guide-transpile">3.2 Transpile</a></li>
    <li style="padding-left:10px"><a href="#guide-triage">3.3 Triage</a></li>
    <li style="padding-left:10px"><a href="#guide-dandelion">3.4 Dandelion</a></li>
    <li><a href="#api-structure">4. API Reference</a></li>
    <li><a href="#cluster-examples">5. Examples</a></li>
    <li style="padding-left:10px"><a href="#periodic-solids">5.1 Periodic Solids</a></li>
    <li style="padding-left:10px"><a href="#sample-output">5.2 Sample Output</a></li>
    <li><a href="#add-pyscf">6. Developer Guide</a></li>
  </ul>
</aside>
"""

    all_in_one_html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>YESCAPE Complete Documentation — Google Sites Edition</title>
<style>
{embed_css}
</style>
</head>
<body>

<div class="google-sites-bar">
  <span class="version-tag">YESCAPE v0.2.0</span>
  <button class="nav-btn-embed" id="themeBtn" type="button" onclick="toggleTheme()">Dark Mode</button>
  <a class="nav-btn-embed" href="https://github.com/Yonsei-Sien/dcdft_tutorial" target="_blank" rel="noopener">GitHub ↗</a>
</div>

<div class="doc-container">
  <main class="content-main" id="docMain">
    {full_body}
    <footer class="doc-footer">
      <div>
        <strong>YESCAPE v0.2.0</strong> — Yonsei Electronic Structure Calculations and Property Evaluation<br>
        Theoretical &amp; Computational Chemistry Laboratory (<a href="https://tccl.yonsei.ac.kr" target="_blank" rel="noopener">TCCL</a>), Department of Chemistry, Yonsei University.
      </div>
      <div>Apache-2.0 License</div>
    </footer>
  </main>
  {full_toc}
</div>

<script>
{js}
</script>
</body>
</html>
"""
    dst_all = OUT_DIR / "all_in_one.html"
    dst_all.write_text(all_in_one_html, encoding="utf-8")
    print(f"Generated {dst_all}")


if __name__ == "__main__":
    build_pages()
