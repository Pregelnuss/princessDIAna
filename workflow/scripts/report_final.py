"""
Final report: the Aim 1 report (when Aim 1 ran) and the AMR report in one HTML file, from the sections
the two reports saved as JSON (same plots, same section switches of config reports:).
"""
import sys

from report_html import load_sections, render

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

parts = []
for key, part_title, prefix in [("species_id", "Part 1: Species identification (Aim 1)", "aim1"),
                                ("amr", "Part 2: AMR detection (Aims 2 + 3)", "amr")]:
    if key not in snakemake.input.keys():
        continue
    report = load_sections(snakemake.input[key])
    # ids prefixed, both reports have e.g. a "databases" section
    sections = [dict(s, id=f"{prefix}-{s['id']}") for s in report["sections"]]
    parts.append((part_title, sections))

subtitle = ("Species identification (Aim 1) and AMR detection (Aims 2 + 3)." if len(parts) == 2 else
            "AMR detection (Aims 2 + 3); Aim 1 did not run (metadata: use_for_aim2: true).")
render(snakemake.output.html, "Final Report", subtitle, parts)
print(f"Final report with {sum(len(s) for _, s in parts)} sections in {len(parts)} part(s)")
