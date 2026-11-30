"""
AMR report (Aims 2 + 3): all AMR visualisations in one self-contained HTML file (images embedded), each
with a short description of what it shows and how to read it, plus the targeted databases and settings.
The sections are also written as JSON for the final report. Which sections are included: config
reports: amr. The species identification (Aim 1) has its own report.
"""
import os
import re
import sys

import pandas as pd

from amr_plotting import parse_families, slug
from report_html import Toggles, esc, fasta_summary, image, key_value_table, render, save_sections, table

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

inp, p = snakemake.input, snakemake.params
threshold = p.threshold

# (input name, title, description) in report order
FIGURES = [
    ("Families of interest", [
        ("posterior_heatmap", "Posterior probability per family and sample",
         "For each family of interest (config: amr_visualization: families_of_interest) and sample, the highest "
         "Noisy-OR posterior of any protein of the family. The number in brackets is how many groups of "
         f"indistinguishable proteins of the family reach a posterior of at least {threshold} (a group counts once, "
         "however many CARD proteins it holds). Grey cells: no protein of the family is in the "
         "peptide-protein graph of the sample. Samples are grouped by species (black lines)."),
        ("resolution", "Isoform resolution",
         "For every detected family: how many groups of proteins with identical peptides (in brackets: CARD "
         "proteins) share the best posterior and compete for its peptides (other genes of the family present in the "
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
         "peptides count once). CARD's family field as it is: a protein that CARD assigns to several families is a "
         "family of its own here (see the next plot). Grey: no protein of the family in the graph."),
        ("family_split_heatmap", "AMR gene families per sample, multi-family entries split",
         "As the previous plot, but a CARD protein with several families (e.g. vanA: 'Van ligase;glycopeptide "
         "resistance gene cluster') counts for each of them, as for the drug classes. Groups of indistinguishable "
         "proteins count once per family."),
        ("family_calls_heatmap", "Family calls and variants",
         "Family-level calls that are not read off one isoform (config: inference: family_calls). Colour: the "
         "family posterior, 1 - prod(1 - P) over all groups of the family's proteins, including proteome proteins "
         "that are copies of the gene (e.g. mecA in an MRSA reference proteome); near-identical isoforms that split "
         "the evidence no longer hide the family. ✓: called, i.e. family posterior ≥ the threshold and at least "
         "min_coherent_peptides confident peptides on one protein of the family (scattered single peptides on "
         "different isoforms of a large family do not count). Below the tick the variant: the one that explains "
         "the most confident family peptides, reported only if a single one does (it then has a peptide that every "
         "other variant lacks); '?' = family certain, variant unresolved; +n: further variants that explain "
         "peptides the first one leaves unexplained. "
         "Families called in at least one sample, CARD's families split as in the previous plot."),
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

EVAL_FIGURES = [
    ("eval_performance", "Performance per method",
     "Sensitivity and specificity of the AMR gene family calls and accuracy of the variant calls against "
     "PCR/NGS, for the same samples and the families of the study, with 95% bootstrap intervals over the "
     "samples. Paper: the study's own MS results (rawDIAtect, reduced CARD database). Conventional: the study's "
     "rule (≥ min_family_peptides peptides that only map to proteins of the family) on this pipeline's search. "
     f"Noisy-OR: highest posterior in the family ≥ {threshold} (read off one isoform). Noisy-OR family: the "
     "family call (posterior over all groups of the family, + enough confident peptides on one protein), its "
     "variant only when a variant-specific peptide was observed; unresolved variants count as not correct. "
     "A variant counts as correct, as in the study, "
     "when the PCR variant is among the reported best isoforms; see the next plot for how many that are."),
    ("eval_variant_resolution", "Variant accuracy against resolution",
     "Every PCR variant: how many variants each method reports as best (x) and whether the PCR variant is "
     "among them (filled) or not (open). Accuracy only means something together with this number: reporting "
     "70 tied isoforms is almost always 'correct'. Here CARD proteins are counted on purpose, not groups: a group "
     "of 70 isoforms with identical peptides is 70 candidate variants (the group count is in variant_calls.tsv)."),
    ("eval_family_matrix", "Calls per sample and family",
     "Every family with a positive result in any method, per sample, coloured by the outcome against "
     "PCR/NGS. The numbers are the evidence each method decides on (Noisy-OR family: family posterior and "
     "confident peptides on one protein)."),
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



# The family subsets (amr_visualization: family_subsets) get the plots of the families of interest
SUBSET_FIGURES = ["posterior_heatmap", "resolution", "isoform_heatmap", "peptide_evidence", "abundance"]
FOI_DESCRIPTIONS = {name: (title, description) for name, title, description in FIGURES[0][1]}

KNOWN = (["overview", "databases", "evaluation", "graph", "bp_convergence", "factor_graphs", "coverage", "detections",
          "amr_detections", "subset_detections", "family_calls_table", "new_calls", "new_calls_by_drug"]
         + [name for _, figures in FIGURES for name, _, _ in figures] + [name for name, _, _ in EVAL_FIGURES]
         + [f"subset_{name}" for name in SUBSET_FIGURES])
on = Toggles(p.toggles, KNOWN, "amr")


def families_list(entries):
    return "".join(f"<li><b>{esc(label)}</b>: {esc(', '.join(patterns))}</li>" for label, patterns in parse_families(entries))


sections = []

def add(key, title, body):
    if on(key):
        sections.append({"id": key, "title": title, "body": body})


# Overview: samples and settings
detections = pd.read_csv(inp.foi_detections, sep="\t", dtype={"Sample_ID": str})
summary = pd.read_csv(inp.sample_summary, sep="\t", dtype={"Sample_ID": str})
species = pd.read_csv(inp.sample_species, sep="\t", dtype=str).fillna("")
subsets = "".join(f"<li><b>{esc(name)}</b>: {esc(', '.join(label for label, _ in parse_families(entries)))}</li>"
                  for name, entries in p.subsets.items())
add("overview", "Overview",
    f"<p>{detections['Sample_ID'].nunique()} samples, AMR proteins count as detected from a posterior of "
    f"{threshold} on. Families of interest and the patterns they are matched with (case-insensitive: "
    "gene name prefix or CARD AMR gene family):</p>"
    f"<ul>{families_list(p.families)}</ul>"
    + (f"<p>Family subsets with their own plots (amr_visualization: family_subsets):</p><ul>{subsets}</ul>" if subsets else "")
    + "<h3>Species per sample</h3><p>Used for the labels of all plots and for the targeted database: the metadata "
      "if the sample is listed there, otherwise the Aim 1 result (Species_Source).</p>" + table(species)
    + "<h3>AMR proteins per sample</h3><p>Counts are groups of indistinguishable proteins (proteins with exactly "
      "the same identified peptides form one group and count once).</p>" + table(summary))


# Targeted databases (one per TaxID) and the settings of the search and the inference
if on("databases"):
    def source(header):
        if header.startswith(p.crap_prefix):
            return "cRAP"
        return "CARD" if "ARO:" in header else "proteome (UniProt)"

    rows = []
    for path in inp.targeted_dbs:
        taxid = re.search(r"consolidated_(\w+)\.fasta$", path).group(1)
        log = os.path.join("logs", "species_id", f"fetch_reference_proteome_{taxid}.log")
        proteomes = []
        if os.path.exists(log):
            with open(log) as f:
                proteomes = [m.group(1) for m in (re.match(r"Downloading (.+)$", l.strip()) for l in f) if m]
        of_taxid = species[species["Species_TaxID"] == taxid]
        rows.append({"TaxID": taxid, "Species": of_taxid["full_species_name"].iloc[0] if len(of_taxid) else "",
                     "Samples": len(of_taxid),
                     "Proteins (after removing duplicate sequences)": fasta_summary(path, source),
                     "UniProt proteome(s)": "; ".join(proteomes) or "(see fetch_reference_proteome log)",
                     "FASTA": path})
    inference = p.inference
    body = ("<p>Per identified species, the targeted database is its UniProt reference proteome(s) + CARD + cRAP, "
            "with duplicate sequences removed (the CARD header is kept). The spectral library is predicted from it "
            "and the DIA-NN search gets it as --fasta.</p>" + table(pd.DataFrame(rows)) +
            "<h3>Database settings</h3>" + key_value_table([
                ("Reference proteomes per taxon", f"{p.max_reference_proteomes} (0 = all), most complete (BUSCO) first"),
                ("CARD", f"{p.card['url']}, " + ("protein homolog models only" if p.card["only_homolog_models"]
                                                 else "all protein models")),
                ("cRAP", f"{p.crap['url']}, headers prefixed with {p.crap_prefix}"),
            ]) +
            "<h3>DIA-NN</h3>" + key_value_table([
                ("Version", f"{p.diann['zip_name']} (release {p.diann['release_tag']})"),
                ("Library (in silico digest, predicted)", p.diann["library_args"]),
                ("Search", "--lib <library> --fasta <targeted database> --qvalue 0.01"),
            ]) +
            "<h3>Peptide-protein graph and Noisy-OR inference</h3>" + key_value_table([
                ("Equivalent residues", ", ".join(inference["equivalent_residues"]) or "none"),
                ("Indistinguishable proteins grouped", inference["group_indistinguishable"]),
                ("Implementation", inference["noisy_or"]),
                ("Prior / leak / inhibition", f"{inference['prior']} / {inference['leak_probability']} / "
                                              f"{inference['inhibition_probability']}"),
                ("Damping / tolerance / max. iterations", f"{inference['damping']} / {inference['tolerance']} / "
                                                          f"{inference['max_iterations']}"),
                ("Detection threshold", f"posterior ≥ {threshold}"),
            ]))
    sections.append({"id": "databases", "title": "Databases and settings", "body": body})


# Comparison with the original study, when the rule ran (evaluation: paper_supplement)
if "eval_metrics" in inp.keys():
    metrics = pd.read_csv(inp.eval_metrics, sep="\t")
    variant_calls = pd.read_csv(inp.eval_variant_calls, sep="\t", dtype={"Sample_ID": str})
    add("evaluation", "Evaluation against the original study",
        "<p>Comparison with Blumenscheit et al. 2026 (Mol Cell Proteomics 25(4) 101539), whose supplementary "
        "tables S8/S9 hold the PCR/NGS truth and the study's MS results per isolate.</p>"
        + table(metrics) + "<h3>Variants</h3>" + table(variant_calls))
    for name, title, description in EVAL_FIGURES:
        add(name, f"Evaluation: {title}", f"<p>{esc(description)}</p>{image(inp[name])}")

# AMR families outside the study's panel (rule new_amr_calls, runs with the evaluation)
if "new_calls" in inp.keys():
    new = pd.read_csv(inp.new_calls, sep="\t", dtype={"Sample_ID": str})
    new_summary = pd.read_csv(inp.new_summary, sep="\t")
    new_families = pd.read_csv(inp.new_families, sep="\t")
    by_drug = pd.read_csv(inp.new_by_drug, sep="\t", dtype={"Sample_ID": str})
    origin_counts = new["Origin"].value_counts().to_dict()
    add("new_calls", "New AMR calls: families outside the study's panel",
        f"<p>{len(new)} family calls in {new['Sample_ID'].nunique()} samples whose called gene is not one of the "
        "study's 29 panel families (config: evaluation: families); calls in a panel family with a non-panel gene "
        "(e.g. AAC(6')-Ii, OXA-51-like) are kept and flagged In_Panel_Family. Origin: "
        + ", ".join(f"{k} {v}" for k, v in origin_counts.items()) + ".</p>"
        "<p><b>Origin</b>, per called gene, first rule that applies: <i>chromosomal</i> = known intrinsic gene of "
        "the genus or a CARD model named after the species (e.g. Ecol_acrA); <i>acquired</i> = typically mobile "
        "gene family (sul, dfr, aminoglycoside-modifying enzymes, armA/rmt, erm, mph, cat, ...), also when the "
        "reference proteome has a copy (reference proteomes include plasmids); <i>likely chromosomal</i> = a copy "
        "in the species' reference proteome, or only efflux, porin or target-alteration mechanisms; <i>likely "
        "acquired</i> = everything else; <i>mixed</i> = genes of different origin in one call.</p>"
        "<p><b>AST guess</b> from table S7 of the study, which lists the antibiotics each isolate is resistant to. "
        "Gram-negatives were tested with AMP, FOX, CTX, CAZ, MEM, GEN, KAN, NAL, CIP and COL (methods of the "
        "study); for staphylococci and enterococci the tested set is every antibiotic resistant in any isolate "
        "of the genus. A tested antibiotic that is not listed is <i>assumed</i> susceptible. The CARD drug classes "
        "of the called gene are mapped to the tested antibiotics; the PCR genes of the isolate explain what their "
        "functional group in S7 (narrow/broad spectrum BLA, ESBL, carbapenemase, aminoglycoside, quinolones, "
        "colistin, MRSA, VRE) covers according to S13. <i>candidate</i>: resistant to an antibiotic that no PCR "
        "gene explains, the call is a possible explanation (weak for chromosomal genes, which need overexpression "
        "or mutation, and for quinolones, usually gyrA/parC mutations); <i>consistent, explained</i>: resistant, "
        "but already explained by the PCR genes; <i>no phenotype</i>: present, isolate susceptible; <i>not "
        "testable</i>: drug class not tested (sulfonamides, trimethoprim, phenicols, ...). The reasoning per call "
        "is in AST_Reasoning. This is an educated guess, not a validation: only the PCR panel and the AST are "
        "ground truth.</p>"
        + image(inp.new_png)
        + "<h3>Calls per origin and AST guess</h3>" + table(new_summary)
        + "<h3>Per family</h3>" + table(new_families)
        + f"<h3>All new calls</h3><p>Also in <code>{esc(inp.new_calls)}</code>.</p>" + table(new))
    interesting = by_drug[by_drug["Verdict"].isin(["explained only by new acquired call(s)",
                                                   "only chromosomal candidates", "unexplained"])]
    verdicts = by_drug[by_drug["AST"] == "R"]["Verdict"].value_counts().to_dict()
    add("new_calls_by_drug", "New AMR calls: resistances per sample and antibiotic",
        f"<p>Every resistant result of the AST (S7) of the samples, and what explains it: "
        + ", ".join(f"{k} {v}" for k, v in verdicts.items()) + ". Shown are the resistances that the PCR genes "
        "do not explain, with the new acquired and chromosomal calls whose drug classes cover the antibiotic; "
        f"all samples and antibiotics, susceptible ones included, are in <code>{esc(inp.new_by_drug)}</code>.</p>"
        + table(interesting))

graph_stats = pd.read_csv(inp.graph_stats, sep="\t", dtype={"Sample_ID": str})
add("graph", "Peptide-protein graph and posteriors",
    "<p>(a) How many proteins each identified peptide maps to: peptides mapping to more than one protein "
    "are the ambiguity the inference has to resolve. (b) Connected components of the graph: proteins "
    "linked by shared peptides compete for the same evidence; AMR isoform families form the large "
    "components. (c) Posteriors of proteome, CARD and cRAP proteins over all samples.</p>"
    + image(inp.graph_overview) + table(graph_stats))
add("bp_convergence", "Belief propagation convergence",
    "<p>Largest change of any posterior per iteration and sample. The run is converged when the curve "
    "drops below the tolerance; a plateau or oscillation above it means the posteriors are not final "
    "(increase inference: damping or max_iterations).</p>" + image(inp.bp_convergence))

for group, figures in FIGURES:
    for name, title, description in figures:
        add(name, f"{group}: {title}", f"<p>{esc(description)}</p>{image(inp[name])}")


def detail_blocks(directory, rows, with_posterior):
    blocks = []
    for row in rows.sort_values(["Family_Group", "Species", "Sample_ID"]).itertuples(index=False):
        path = os.path.join(directory, f"{slug(row.Sample_ID)}__{slug(row.Family_Group)}.png")
        if os.path.exists(path):
            extra = f", P = {row.Best_Posterior:.2f}" if with_posterior else ""
            blocks.append(f"<details><summary>{esc(row.Family_Group)}: {esc(row.Best_Gene)} in {esc(row.Sample_ID)} "
                          f"({esc(row.Species)}){extra}</summary>{image(path)}</details>")
    return blocks


# Factor graphs of the families of interest: the detected ones embedded, the rest listed
hc = detections[detections["Best_Posterior"] >= threshold]
if on("factor_graphs"):
    graph_dir = inp.factor_graphs
    blocks = detail_blocks(graph_dir, hc, True)
    n_other = len([f for f in os.listdir(graph_dir) if f.endswith(".png")]) - len(blocks)
    sections.append({"id": "factor_graphs", "title": "Families of interest: local factor graphs", "body":
        "<p>Local factor graph of the best protein of every family of interest in every sample where it reaches "
        f"a posterior of at least {threshold} (click to open). Squares are proteins coloured by posterior, the red "
        "frame marks the protein; circles are its peptides (dark: low PEP, orange frame: shared). The graph shows "
        "which other proteins compete for the same peptides." +
        (f" {n_other} further graphs of families below the threshold are in <code>{esc(graph_dir)}</code>."
         if n_other > 0 else "") + "</p>" + ("".join(blocks) or "<p>None above the threshold.</p>")})

if on("coverage"):
    blocks = detail_blocks(inp.coverage, hc, False)
    sections.append({"id": "coverage", "title": "Families of interest: peptide coverage and isoform positions", "body":
        "<p>Identified peptides along the sequence of the best protein of every detected family (click to "
        "open), coloured by specificity. Red ticks: positions where isoforms tied with it differ, grey "
        "ticks: positions where the other family members differ. Isoforms can only be told apart when a "
        "peptide covers a red position; uncovered red positions are where a targeted assay would help.</p>"
        + ("".join(blocks) or "<p>None above the threshold.</p>")})

add("detections", "Families of interest: numbers per sample",
    f"<p>The numbers behind the family plots (also in <code>{esc(inp.foi_detections)}</code>).</p>" + table(detections))

amr_table = pd.read_csv(inp.detections_table, sep="\t", dtype={"Sample_ID": str})
add("amr_detections", "All AMR proteins: detected groups per sample",
    f"<p>Detected protein groups (posterior ≥ {threshold}) per sample with all their indistinguishable "
    f"members (also in <code>{esc(inp.detections_table)}</code>).</p>" + table(amr_table))

# Family calls and, separately, variant calls (amr_families.py)
fc = pd.read_csv(inp.family_calls_table, sep="\t", dtype={"Sample_ID": str})
if len(fc):
    called = fc[fc["Family_Call"].astype(bool)]
    cols = ["Sample_ID", "Species", "Family", "Family_Posterior", "Coherent_Peptides", "Best_Isoform",
            "Best_Isoform_Posterior", "Groups_In_Graph", "Groups_GE_Threshold", "Proteome_Homologs",
            "Variant_Status", "Variant_Call"]
    status = called["Variant_Status"].value_counts().to_dict()
    add("family_calls_table", "Family calls and variants: numbers per sample",
        f"<p>{len(called)} family calls in {called['Sample_ID'].nunique()} samples; variant resolved in "
        f"{status.get('resolved', 0)}, unresolved in {status.get('unresolved', 0)}. The family is called from "
        "all groups of the family (family posterior) and needs enough confident peptides on one protein "
        "(Coherent_Peptides); the variant is the one that explains the most confident family peptides, only "
        "given if a single variant does. Best_Isoform_Posterior is the old, single-isoform value for comparison. Groups_* count groups "
        "of indistinguishable proteins (a group counts once); (+n) after a variant: further CARD proteins with "
        f"the same peptides. All families, called or not, are in <code>{esc(inp.family_calls_table)}</code>.</p>"
        + table(called[cols]))

# Family subsets: the same plots as for the families of interest, restricted to the subset's families
for name, entries in p.subsets.items():
    families = ", ".join(label for label, _ in parse_families(entries))
    for fig in SUBSET_FIGURES:
        if on(f"subset_{fig}"):
            title, description = FOI_DESCRIPTIONS[fig]
            sections.append({"id": f"subset_{slug(name)}_{fig}", "title": f"{name} ({families}): {title}",
                             "body": f"<p>Only the families {esc(families)} (amr_visualization: family_subsets: "
                                     f"{esc(name)}). {esc(description)}</p>{image(inp[f'subset_{slug(name)}_{fig}'])}"})
    if on("subset_detections"):
        d = pd.read_csv(inp[f"subset_{slug(name)}_detections"], sep="\t", dtype={"Sample_ID": str})
        sections.append({"id": f"subset_{slug(name)}_detections", "title": f"{name} ({families}): numbers per sample",
                         "body": table(d)})

title = "AMR Detection Report"
subtitle = "Noisy-OR posteriors on DIA-NN peptide evidence, CARD annotation."
render(snakemake.output.html, title, subtitle, [(None, sections)])
save_sections(snakemake.output.sections, title, sections)
print(f"Report with {len(sections)} sections written to {snakemake.output.html}, "
      f"left out by the config: {on.skipped or 'none'}")
