"""
Helpers shared by the HTML reports (Aim 1, AMR, final): embedded images and tables, the section
switches of the config (reports:), the page template, and the sections as JSON, so the final report can
put the Aim 1 and the AMR report together without making the plots again.

A section is a dict {"id", "title", "body"}; body is HTML.
"""
import base64
import html
import json
import os
from datetime import datetime

import pandas as pd


def esc(text):
    return html.escape(str(text))


def image(path):
    with open(path, "rb") as f:
        return f'<img src="data:image/png;base64,{base64.b64encode(f.read()).decode()}" alt="{esc(os.path.basename(path))}">'


def table(df, max_rows=200):
    note = f"<p class='note'>First {max_rows} of {len(df)} rows, see the TSV for all.</p>" if len(df) > max_rows else ""
    return df.head(max_rows).to_html(index=False, na_rep="", float_format=lambda x: f"{x:.3f}", border=0) + note


def key_value_table(rows):
    """[(setting, value)] -> two-column HTML table; values are escaped."""
    body = "".join(f"<tr><th>{esc(k)}</th><td>{esc(v)}</td></tr>" for k, v in rows)
    return f"<table class='kv'>{body}</table>"


class Toggles:
    """
    The section switches of one report (config: reports: <report>). A missing switch counts as true, so a
    config without the reports block includes everything; unknown switches are reported (typos).
    """

    def __init__(self, switches, known, report):
        self.switches = dict(switches or {})
        unknown = sorted(set(self.switches) - set(known))
        if unknown:
            print(f"WARNING: unknown section switches in reports: {report}: {unknown}. Known: {sorted(known)}")
        self.skipped = []

    def __call__(self, key):
        on = bool(self.switches.get(key, True))
        if not on:
            self.skipped.append(key)
        return on


def save_sections(path, title, sections):
    with open(path, "w") as f:
        json.dump({"title": title, "sections": sections}, f)


def load_sections(path):
    with open(path) as f:
        return json.load(f)


STYLE = """
:root { --bg: #ffffff; --fg: #1f2328; --muted: #59636e; --line: #d1d9e0; --accent: #0969da; --row: #f6f8fa; }
@media (prefers-color-scheme: dark) {
  :root { --bg: #0d1117; --fg: #e6edf3; --muted: #9198a1; --line: #3d444d; --accent: #4493f8; --row: #151b23; }
}
body { background: var(--bg); color: var(--fg); font: 15px/1.5 system-ui, sans-serif; margin: 0 auto;
       max-width: 1200px; padding: 0 16px 48px; }
h1 { margin-top: 32px; } h2 { border-bottom: 1px solid var(--line); padding-bottom: 4px; margin-top: 40px; }
h1.part { margin-top: 64px; border-bottom: 3px solid var(--accent); padding-bottom: 6px; }
a { color: var(--accent); } .note, .meta { color: var(--muted); font-size: 13px; }
img { max-width: 100%; height: auto; background: #fff; border: 1px solid var(--line); border-radius: 4px; }
table { border-collapse: collapse; font-size: 12px; display: block; overflow-x: auto; max-width: 100%; }
th, td { padding: 3px 8px; border-bottom: 1px solid var(--line); text-align: left; white-space: nowrap; }
table.kv th { color: var(--muted); font-weight: normal; } table.kv td { white-space: normal; }
tr:nth-child(even) td { background: var(--row); }
details { margin: 6px 0; } summary { cursor: pointer; }
code { font-size: 13px; }
"""


def render(path, title, subtitle, parts):
    """
    Write the HTML page. parts: [(part_title or None, sections)]; with several parts the table of
    contents and the page are grouped by part.
    """
    nav, content = [], []
    for part_title, sections in parts:
        items = "".join(f'<li><a href="#{esc(s["id"])}">{esc(s["title"])}</a></li>' for s in sections)
        body = "".join(f'<section id="{esc(s["id"])}"><h2>{esc(s["title"])}</h2>{s["body"]}</section>' for s in sections)
        if part_title:
            nav.append(f"<li><b>{esc(part_title)}</b><ol>{items}</ol></li>")
            content.append(f'<h1 class="part">{esc(part_title)}</h1>{body}')
        else:
            nav.append(items)
            content.append(body)
    with open(path, "w") as f:
        f.write(f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title)}</title>
<style>{STYLE}</style></head><body>
<h1>{esc(title)}</h1>
<p class="meta">Generated {datetime.now().strftime('%Y-%m-%d %H:%M')} by the princessDIAna pipeline. {esc(subtitle)}</p>
<nav><ol>{"".join(nav)}</ol></nav>
{"".join(content)}
</body></html>""")


###
### Databases
###

def count_fasta(path, classify=None):
    """Number of entries of a FASTA, or {class: number} with classify(header) -> class."""
    counts = {}
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                key = classify(line[1:].decode(errors="replace")) if classify else "all"
                counts[key] = counts.get(key, 0) + 1
    return counts if classify else counts.get("all", 0)


def fasta_summary(path, classify):
    counts = count_fasta(path, classify)
    return ", ".join(f"{v:,} {k}" for k, v in sorted(counts.items(), key=lambda kv: -kv[1])) or "empty"


def read_params(path, keys):
    """Values of some keys of an MSFragger / DIA-Umpire params file."""
    values = {}
    if not os.path.exists(path):
        return values
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if "=" in line:
                k, v = (x.strip() for x in line.split("=", 1))
                if k in keys:
                    values[k] = v
    return values


def file_table(paths):
    rows = [{"File": p, "Size (MB)": round(os.path.getsize(p) / 1e6, 1) if os.path.exists(p) else None} for p in paths]
    return table(pd.DataFrame(rows))
