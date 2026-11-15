"""
All AMR visualisations in one self-contained HTML file (images embedded), each with a short description
of what it shows and how to read it.
"""
import base64
import html
import os
import sys
from datetime import datetime

import pandas as pd

from amr_plotting import slug

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

threshold = snakemake.params.threshold

# (input name, title, description) in report order
FIGURES = [
    ("Families of interest", [
        ("posterior_heatmap", "Posterior probability per family and sample",
         "For each family of interest (config: amr_visualization: families_of_interest) and sample, the highest "
         "Noisy-OR posterior of any protein of the family. The number in brackets is how many proteins of the "
         f"family reach a posterior of at least {threshold}. Grey cells: no protein of the family is in the "
         "peptide-protein graph of the sample. Samples are grouped by species (black lines)."),
        ("resolution", "Isoform resolution",
         "For every detected family: how many CARD proteins (in brackets: groups of proteins with identical "
         "peptides) share the best posterior and compete for its peptides (other genes of the family present in the "
         "same sample do not count). 1 means the peptides single out one isoform; large numbers mean the "
         "family is certain but the variant is not, whatever the posterior says."),
        ("isoform_heatmap", "Posterior probability per isoform",
         "Every protein (isoform) of the families of interest with its posterior per sample, the isoforms with "
         "the highest posteriors first. A single bright cell among dark ones means the peptides resolve the isoform; "
         "several similar values within a family mean the isoforms cannot be told apart."),
        ("peptide_evidence", "Peptide evidence per family",
         "Peptides of each family split by how specific they are: unique to one protein (isoform-specific), "
         "shared only between proteins of the same family (family-level evidence, isoform ambiguous), or shared "
         "with proteins outside the family (e.g. with the species proteome). Families with only orange peptides "
         "rest on evidence that other proteins explain as well."),
        ("abundance", "Abundance",
         "Intensity of the family-specific peptides as a share of all identified peptide intensity of the sample. "
         "Separates highly expressed resistance proteins from trace detections; shares of different families are "
         "only roughly comparable (peptide response differs)."),
        ("sensitivity", "Robustness to the Noisy-OR parameters",
         "The highest posterior of every family and sample, recomputed by belief propagation for each combination "
         "of prior and leak probability (config: amr_visualization: sensitivity). The red frame marks the configured "
         f"values. A call that stays on the same side of {threshold} along its row does not depend on these choices."),
    ]),
    ("All AMR proteins", [
        ("heatmap_per_sample", "AMR gene families per sample",
         f"CARD AMR gene families with a posterior of at least {threshold} in at least one sample: highest posterior, "
         "in brackets the number of detected groups of indistinguishable proteins (proteins with exactly the same "
         "peptides count once). Grey: no protein of the family in the graph."),
        ("isoform_heatmap_per_sample", "Best 50 protein groups per sample",
         "The 50 detected protein groups with the highest posteriors, sorted by gene family, with their posterior "
         "per sample. (+n): further CARD proteins with exactly the same peptides."),
        ("drug_class", "Drug classes",
         f"Per CARD drug class, the number of detected AMR gene families (posterior ≥ {threshold}) that confer "
         "resistance to it. A gene family with several drug classes counts for each; this is the predicted "
         "resistance profile, not a measured phenotype."),
        ("mechanism", "Resistance mechanisms",
         f"Per CARD resistance mechanism, the number of detected AMR gene families (posterior ≥ {threshold})."),
        ("posterior_vs_peptides", "Posterior against peptide evidence",
         "One point per AMR protein group: number of identified peptides against the posterior, green when at "
         "least one peptide is unique to the protein. Shows how far the posterior follows plain peptide counting, "
         "and which proteins are called on shared peptides only."),
        ("factor_graph", "Local factor graph of the most ambiguous AMR protein",
         "The detected AMR protein with the most shared peptides, its peptides and all other proteins that "
         "share them (squares, coloured by posterior; red frame: the protein itself). Peptides are circles, dark "
         "for a low DIA-NN PEP, with an orange frame when they map to more than one protein."),
    ]),
]

SPECIES_FIGURES = [
    ("species_overview", "Dominant taxon per sample",
     "Species-specific peptides of the dominant taxon (bar) and of the runner-up (tick) per sample and method, "
     "with the dominant taxon's share of all species-specific peptides. Orange bars are not confident "
     "(config: species_id: min_specific_peptides / min_fraction)."),
    ("species_agreement", "Agreement with the metadata",
     "Taxon inferred per sample and method against the metadata. Green: agrees (same taxon, or one lies in the "
     "lineage of the other, e.g. species vs. species complex); red: disagrees; grey: sample not in the metadata."),
    ("species_mismatches", "Disagreeing samples",
     "Every sample and method that disagrees with the metadata: its top taxa by species-specific peptides, with "
     "the inferred taxon in red and the metadata taxon in green (appended with its rank when it is not among the "
     "top). A metadata taxon with almost no evidence points to a sample mix-up or wrong metadata; one close "
     "behind the inferred taxon to closely related species the pass-1 database cannot separate."),
]

EVAL_FIGURES = [
    ("eval_performance", "Performance per method",
     "Sensitivity and specificity of the AMR gene family calls and accuracy of the variant calls against "
     "PCR/NGS, for the same samples and the families of the study, with 95% bootstrap intervals over the "
     "samples. Paper: the study's own MS results (rawDIAtect, reduced CARD database). Conventional: the study's "
     "rule (≥ min_family_peptides peptides that only map to proteins of the family) on this pipeline's search. "
     f"Noisy-OR: highest posterior in the family ≥ {threshold}. A variant counts as correct, as in the study, "
     "when the PCR variant is among the reported best isoforms; see the next plot for how many that are."),
    ("eval_variant_resolution", "Variant accuracy against resolution",
     "Every PCR variant: how many variants each method reports as best (x) and whether the PCR variant is "
     "among them (filled) or not (open). Accuracy only means something together with this number: reporting "
     "70 tied isoforms is almost always 'correct'."),
    ("eval_family_matrix", "Calls per sample and family",
     "Every family with a positive result in any method, per sample, coloured by the outcome against "
     "PCR/NGS. The numbers are the evidence each method decides on."),
    ("eval_upset", "Calls shared between the methods",
     "Sample-family pairs called positive by PCR/NGS and each method, by combination. Shows which families "
     "only one method finds and which false positives the methods share."),
    ("eval_posterior_vs_peptides", "Posterior against family peptides",
     "Every family with proteins in the graph: family-specific peptides (the conventional evidence) against the "
     "highest posterior, coloured by the PCR/NGS truth. Points above the dotted and left of the dashed line are "
     "found only by Noisy-OR."),
    ("eval_threshold", "Calls over the posterior threshold",
     "Sensitivity and specificity of the Noisy-OR family calls for every posterior threshold, with the "
     "conventional and the study's values as horizontal lines."),
    ("eval_posteriors", "Posteriors against the truth",
     "Left: highest posterior of every family that has proteins in the graph, for families present and "
     "absent according to PCR/NGS. Right: posterior of the PCR variant against all other isoforms of its "
     "family. Isoforms are resolved when the PCR variant stands apart from the grey cloud."),
]


def image(path):
    with open(path, "rb") as f:
        return f'<img src="data:image/png;base64,{base64.b64encode(f.read()).decode()}" alt="{html.escape(os.path.basename(path))}">'


def table(df, max_rows=200):
    note = f"<p class='note'>First {max_rows} of {len(df)} rows, see the TSV for all.</p>" if len(df) > max_rows else ""
    return df.head(max_rows).to_html(index=False, na_rep="", float_format=lambda x: f"{x:.3f}", border=0) + note


sections = []
toc = []

# Overview: samples and settings
detections = pd.read_csv(snakemake.input.foi_detections, sep="\t", dtype={"Sample_ID": str})
summary = pd.read_csv(snakemake.input.sample_summary, sep="\t", dtype={"Sample_ID": str})
families = "".join(
    f"<li><b>{html.escape(str(label))}</b>: {html.escape(', '.join(map(str, p if isinstance(p, list) else [p])))}</li>"
    for entry in snakemake.params.families
    for label, p in (entry.items() if isinstance(entry, dict) else [(entry, entry)]))
species = pd.read_csv(snakemake.input.sample_species, sep="\t", dtype=str).fillna("")
overview = (f"<p>{detections['Sample_ID'].nunique()} samples, AMR proteins count as detected from a posterior of "
            f"{threshold} on. Families of interest and the patterns they are matched with (case-insensitive: "
            "gene name prefix or CARD AMR gene family):</p>"
            f"<ul>{families}</ul>"
            "<h3>Species per sample</h3><p>Used for the labels of all plots: the metadata if the sample is listed "
            "there, otherwise the Aim 1 result (Species_Source).</p>" + table(species) +
            f"<h3>AMR proteins per sample</h3>{table(summary)}")
sections.append(("overview", "Overview", overview))

# Species identification (Aim 1), when it ran
if "species_overview" in snakemake.input.keys():
    sections.append(("species_id", "Species identification (Aim 1)",
                     "<p>Dominant taxon per sample from the pass-1 search (results/species_id/summary.tsv)"
                     + (", compared with the metadata." if "species_agreement" in snakemake.input.keys() else
                        "; no metadata to compare with.") + "</p>"))
    for name, title, description in SPECIES_FIGURES:
        if name in snakemake.input.keys():
            sections.append((name, f"Aim 1: {title}", f"<p>{html.escape(description)}</p>{image(snakemake.input[name])}"))
    if "species_mismatch_table" in snakemake.input.keys():
        mism = pd.read_csv(snakemake.input.species_mismatch_table, sep="\t", dtype=str)
        if len(mism):
            sections.append(("species_mismatch_table", "Aim 1: disagreeing samples (numbers)", table(mism)))

# Comparison with the original study, when the rule ran (evaluation: paper_supplement)
if "eval_metrics" in snakemake.input.keys():
    metrics = pd.read_csv(snakemake.input.eval_metrics, sep="\t")
    variant_calls = pd.read_csv(snakemake.input.eval_variant_calls, sep="\t", dtype={"Sample_ID": str})
    body = ("<p>Comparison with Blumenscheit et al. 2026 (Mol Cell Proteomics 25(4) 101539), whose supplementary "
            "tables S8/S9 hold the PCR/NGS truth and the study's MS results per isolate.</p>"
            + table(metrics) + "<h3>Variants</h3>" + table(variant_calls))
    sections.append(("evaluation", "Evaluation against the original study", body))
    for name, title, description in EVAL_FIGURES:
        sections.append((name, f"Evaluation: {title}",
                         f"<p>{html.escape(description)}</p>{image(snakemake.input[name])}"))

graph_stats = pd.read_csv(snakemake.input.graph_stats, sep="\t", dtype={"Sample_ID": str})
sections.append(("graph", "Peptide-protein graph and posteriors",
                 "<p>(a) How many proteins each identified peptide maps to: peptides mapping to more than one protein "
                 "are the ambiguity the inference has to resolve. (b) Connected components of the graph: proteins "
                 "linked by shared peptides compete for the same evidence; AMR isoform families form the large "
                 "components. (c) Posteriors of proteome, CARD and cRAP proteins over all samples.</p>"
                 + image(snakemake.input.graph_overview) + table(graph_stats)))
sections.append(("bp_convergence", "Belief propagation convergence",
                 "<p>Largest change of any posterior per iteration and sample. The run is converged when the curve "
                 "drops below the tolerance; a plateau or oscillation above it means the posteriors are not final "
                 "(increase inference: damping or max_iterations).</p>" + image(snakemake.input.bp_convergence)))

for group, figures in FIGURES:
    for name, title, description in figures:
        anchor = name
        body = f"<p>{html.escape(description)}</p>{image(snakemake.input[name])}"
        sections.append((anchor, f"{group}: {title}", body))

# Factor graphs of the families of interest: the detected ones embedded, the rest listed
graph_dir = snakemake.input.factor_graphs
hc = detections[detections["Best_Posterior"] >= threshold]
blocks = []
for row in hc.sort_values(["Family_Group", "Species", "Sample_ID"]).itertuples(index=False):
    path = os.path.join(graph_dir, f"{slug(row.Sample_ID)}__{slug(row.Family_Group)}.png")
    if os.path.exists(path):
        blocks.append(f"<details><summary>{html.escape(row.Family_Group)}: {html.escape(str(row.Best_Gene))} "
                      f"in {html.escape(row.Sample_ID)} ({html.escape(row.Species)}), P = {row.Best_Posterior:.2f}"
                      f"</summary>{image(path)}</details>")
n_other = len([f for f in os.listdir(graph_dir) if f.endswith(".png")]) - len(blocks)
graphs = ("<p>Local factor graph of the best protein of every family of interest in every sample where it reaches "
          f"a posterior of at least {threshold} (click to open). Squares are proteins coloured by posterior, the red "
          "frame marks the protein; circles are its peptides (dark: low PEP, orange frame: shared). The graph shows "
          "which other proteins compete for the same peptides." +
          (f" {n_other} further graphs of families below the threshold are in <code>{html.escape(graph_dir)}</code>."
           if n_other > 0 else "") + "</p>" + ("".join(blocks) or "<p>None above the threshold.</p>"))
sections.append(("factor_graphs", "Families of interest: local factor graphs", graphs))

cov_dir = snakemake.input.coverage
blocks = []
for row in hc.sort_values(["Family_Group", "Species", "Sample_ID"]).itertuples(index=False):
    path = os.path.join(cov_dir, f"{slug(row.Sample_ID)}__{slug(row.Family_Group)}.png")
    if os.path.exists(path):
        blocks.append(f"<details><summary>{html.escape(row.Family_Group)}: {html.escape(str(row.Best_Gene))} "
                      f"in {html.escape(row.Sample_ID)} ({html.escape(row.Species)})</summary>{image(path)}</details>")
sections.append(("coverage", "Families of interest: peptide coverage and isoform positions",
                 "<p>Identified peptides along the sequence of the best protein of every detected family (click to "
                 "open), coloured by specificity. Red ticks: positions where isoforms tied with it differ, grey "
                 "ticks: positions where the other family members differ. Isoforms can only be told apart when a "
                 "peptide covers a red position; uncovered red positions are where a targeted assay would help.</p>"
                 + ("".join(blocks) or "<p>None above the threshold.</p>")))

sections.append(("detections", "Families of interest: numbers per sample",
                 "<p>The numbers behind the family plots (also in "
                 f"<code>{html.escape(snakemake.input.foi_detections)}</code>).</p>" + table(detections)))

amr_table = pd.read_csv(snakemake.input.detections_table, sep="\t", dtype={"Sample_ID": str})
sections.append(("amr_detections", "All AMR proteins: detected groups per sample",
                 f"<p>Detected protein groups (posterior ≥ {threshold}) per sample with all their indistinguishable "
                 f"members (also in <code>{html.escape(snakemake.input.detections_table)}</code>).</p>" + table(amr_table)))

nav = "".join(f'<li><a href="#{a}">{html.escape(t)}</a></li>' for a, t, _ in sections)
content = "".join(f'<section id="{a}"><h2>{html.escape(t)}</h2>{b}</section>' for a, t, b in sections)

with open(snakemake.output.html, "w") as f:
    f.write(f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>AMR Detection Report</title>
<style>
:root {{ --bg: #ffffff; --fg: #1f2328; --muted: #59636e; --line: #d1d9e0; --accent: #0969da; --row: #f6f8fa; }}
@media (prefers-color-scheme: dark) {{
  :root {{ --bg: #0d1117; --fg: #e6edf3; --muted: #9198a1; --line: #3d444d; --accent: #4493f8; --row: #151b23; }}
}}
body {{ background: var(--bg); color: var(--fg); font: 15px/1.5 system-ui, sans-serif; margin: 0 auto;
        max-width: 1200px; padding: 0 16px 48px; }}
h1 {{ margin-top: 32px; }} h2 {{ border-bottom: 1px solid var(--line); padding-bottom: 4px; margin-top: 40px; }}
a {{ color: var(--accent); }} .note, .meta {{ color: var(--muted); font-size: 13px; }}
img {{ max-width: 100%; height: auto; background: #fff; border: 1px solid var(--line); border-radius: 4px; }}
table {{ border-collapse: collapse; font-size: 12px; display: block; overflow-x: auto; max-width: 100%; }}
th, td {{ padding: 3px 8px; border-bottom: 1px solid var(--line); text-align: left; white-space: nowrap; }}
tr:nth-child(even) td {{ background: var(--row); }}
details {{ margin: 6px 0; }} summary {{ cursor: pointer; }}
code {{ font-size: 13px; }}
</style></head><body>
<h1>AMR Detection Report</h1>
<p class="meta">Generated {datetime.now().strftime('%Y-%m-%d %H:%M')} by the princessDIAna pipeline
(Noisy-OR posteriors on DIA-NN peptide evidence, CARD annotation).</p>
<nav><ol>{nav}</ol></nav>
{content}
</body></html>""")

print(f"Report with {len(sections)} sections written to {snakemake.output.html}")
