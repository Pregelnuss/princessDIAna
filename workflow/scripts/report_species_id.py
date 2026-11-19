"""
Aim 1 (species identification) report: summary, the databases and search settings from the config, and
the species plots, as one self-contained HTML file. The sections are also written as JSON for the final
report. Which sections are included: config reports: species_id.
"""
import os
import sys

import pandas as pd

from report_html import Toggles, count_fasta, esc, image, key_value_table, read_params, render, save_sections, table
from taxonomy import Taxonomy

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

inp, p = snakemake.input, snakemake.params
cfg = p.species_id
on = Toggles(p.toggles, ["summary", "databases", "overview", "agreement", "mismatches", "mismatch_table"], "species_id")
has_metadata = "agreement" in inp.keys()

summary = pd.read_csv(inp.summary, sep="\t", dtype=str).fillna("")
sections = []

###
### Summary
###

if on("summary"):
    n_samples = summary["sample"].nunique()
    aim2 = summary[summary["used_for_aim2"].str.lower() == "true"]
    confident = (aim2["confident"].str.lower() == "true").sum()
    text = (f"<p>{n_samples} samples, method(s): {esc(', '.join(p.methods))}. The result of "
            f"<b>{esc(p.aim2_method)}</b> decides the targeted database of Aim 2; {confident} of {len(aim2)} of its "
            f"calls are confident (≥ {cfg['min_specific_peptides']} peptides specific to the {esc(cfg['rank'])} and "
            f"≥ {float(cfg['min_fraction']):.0%} of all species-specific peptides).")
    if has_metadata and "agrees_with_metadata" in summary.columns:
        checked = aim2[aim2["agrees_with_metadata"] != ""]
        agree = (checked["agrees_with_metadata"].str.lower() == "true").sum()
        text += f" {agree} of {len(checked)} agree with the metadata."
    if p.use_metadata_for_aim2:
        text += (" <b>Note:</b> metadata: use_for_aim2 is true, so Aim 2 uses the metadata TaxIDs and not these "
                 "results.")
    columns = [c for c in ["sample", "method", "name", "taxid", "specific_peptides", "fraction_specific", "confident",
                           "second_name", "second_specific_peptides", "used_for_aim2", "metadata_name",
                           "agrees_with_metadata"] if c in summary.columns]
    sections.append({"id": "summary", "title": "Summary",
                     "body": text + "</p>" + table(summary[columns]) +
                             f"<p class='note'>All columns: <code>{esc(inp.summary)}</code></p>"})

###
### Databases and search settings (from the config)
###

if on("databases"):
    tax = Taxonomy(inp.nodes, inp.names, inp.merged)
    taxids = [str(t) for t in cfg["pass1_taxids"]]
    taxa = ", ".join(f"{t} ({tax.name.get(tax.resolve(t), 'unknown TaxID')})" for t in taxids)
    db_kind = {"swissprot_bacteria": "UniProt Swiss-Prot (reviewed) entries of the TaxIDs",
               "reference_proteomes": "all UniProt entries of a reference proteome (keyword KW-1185) of the TaxIDs"}
    n_target = count_fasta(inp.pass1_target)
    searched = count_fasta(inp.pass1_db, lambda h: "decoy" if h.startswith("rev_") else "target")
    # Philosopher's contaminants carry UniProt headers like the targets, so they are counted as the difference
    n_contam = searched.get("target", 0) - n_target
    pass1 = key_value_table([
        ("Database", f"{cfg['pass1_db']}: {db_kind.get(cfg['pass1_db'], '')}"),
        ("TaxIDs (pass1_taxids)", taxa),
        ("Target proteins", f"{n_target:,} ({os.path.getsize(inp.pass1_target) / 1e6:,.0f} MB, {inp.pass1_target})"),
        ("Searched database", f"{n_target:,} targets + {max(n_contam, 0):,} contaminants (Philosopher --contam) + "
                              f"{searched.get('decoy', 0):,} reversed decoys (rev_), {inp.pass1_db}"),
        ("UniProt", p.uniprot_url),
    ])

    keys = ["precursor_mass_lower", "precursor_mass_upper", "precursor_mass_units", "fragment_mass_tolerance",
            "fragment_mass_units", "data_type", "search_enzyme_name_1", "allowed_missed_cleavage_1",
            "variable_mod_01", "variable_mod_02", "max_variable_mods_per_peptide", "isotope_error", "calibrate_mass"]
    rows = []
    for method in p.methods:
        params_file = p.params_files[method]
        v = read_params(params_file, keys)
        units = {"0": "Da", "1": "ppm"}
        rows.append({
            "Method": method,
            "Spectra": {"diaumpire": "DIA-Umpire SE pseudo-MS/MS (Q1-Q3)", "msfragger_dia": "DIA mzML directly",
                        "diatracer": "diaTracer pseudo-MS/MS from the .d"}[method],
            "MSFragger params": params_file,
            "Precursor": f"{v.get('precursor_mass_lower', '?')} to {v.get('precursor_mass_upper', '?')} "
                         f"{units.get(v.get('precursor_mass_units'), '')}",
            "Fragment": f"{v.get('fragment_mass_tolerance', '?')} {units.get(v.get('fragment_mass_units'), '')}",
            "Data type": {"0": "DDA", "1": "DIA", "2": "GPF-DIA"}.get(v.get("data_type"), v.get("data_type", "?")),
            "Enzyme": f"{v.get('search_enzyme_name_1', '?')}, {v.get('allowed_missed_cleavage_1', '?')} missed",
            "Variable mods": "; ".join(v[k] for k in ["variable_mod_01", "variable_mod_02"] if v.get(k)),
            "Isotope error": v.get("isotope_error", ""),
            "Calibration": v.get("calibrate_mass", ""),
            "Used for Aim 2": method == p.aim2_method,
        })
    search = table(pd.DataFrame(rows))

    tools = key_value_table([
        ("Input format", f"{p.input_format} ({'Thermo .raw -> mzML' if p.input_format == 'raw' else 'timsTOF .d (diaPASEF)'})"),
        ("MSFragger", p.tools["msfragger_jar"]),
        ("Database split", f"{p.tools['msfragger_db_split']} parts (DDA), {p.tools['msfragger_dia_db_split']} parts (DIA)"),
        *([("DIA-Umpire", p.tools["diaumpire_version"])] if "diaumpire" in p.methods else []),
        *([("diaTracer", f"{p.tools['diatracer_jar']}, " + ", ".join(f"{k} {v}" for k, v in cfg["diatracer"].items()))]
          if "diatracer" in p.methods else []),
        ("PeptideProphet", cfg["peptideprophet"]),
        ("ProteinProphet", cfg["proteinprophet"]),
        ("Filter (FDR)", cfg["filter"]),
    ])
    calling = key_value_table([
        ("Rank", cfg["rank"]),
        ("Confident call", f"≥ {cfg['min_specific_peptides']} peptides specific to the top taxon and ≥ "
                           f"{float(cfg['min_fraction']):.0%} of all taxon-specific peptides"),
        ("Pass 2 (targeted database)", f"UniProt reference proteome(s) of the identified taxon "
                                       f"(max_reference_proteomes: {cfg['max_reference_proteomes']}, 0 = all) "
                                       f"+ CARD + cRAP, see the AMR report"),
    ])
    sections.append({"id": "databases", "title": "Databases and search settings",
                     "body": "<h3>Pass-1 database</h3>" + pass1 + "<h3>Search per method</h3>" + search +
                             "<h3>Tools and FDR filtering</h3>" + tools + "<h3>Taxon calling</h3>" + calling})

###
### Plots
###

FIGURES = [
    ("overview", "Dominant taxon per sample",
     "Species-specific peptides of the dominant taxon (bar) and of the runner-up (tick) per sample and method, "
     "with the dominant taxon's share of all species-specific peptides. Orange bars are not confident "
     "(config: species_id: min_specific_peptides / min_fraction)."),
    ("agreement", "Agreement with the metadata",
     "Taxon inferred per sample and method against the metadata. Green: agrees (same taxon, or one lies in the "
     "lineage of the other, e.g. species vs. species complex); red: disagrees; grey: sample not in the metadata."),
    ("mismatches", "Disagreeing samples",
     "Every sample and method that disagrees with the metadata: its top taxa by species-specific peptides, with "
     "the inferred taxon in red and the metadata taxon in green (appended with its rank when it is not among the "
     "top). A metadata taxon with almost no evidence points to a sample mix-up or wrong metadata; one close "
     "behind the inferred taxon to closely related species the pass-1 database cannot separate."),
]
for name, title, description in FIGURES:
    if name in inp.keys() and on(name):
        sections.append({"id": name, "title": title, "body": f"<p>{esc(description)}</p>{image(inp[name])}"})
if "mismatch_table" in inp.keys() and on("mismatch_table"):
    mism = pd.read_csv(inp.mismatch_table, sep="\t", dtype=str)
    if len(mism):
        sections.append({"id": "mismatch_table", "title": "Disagreeing samples (numbers)", "body": table(mism)})

title = "Species Identification Report"
subtitle = "Aim 1: dominant taxon per sample from a pass-1 MSFragger search, Philosopher FDR filtering."
render(snakemake.output.html, title, subtitle, [(None, sections)])
save_sections(snakemake.output.sections, title, sections)
print(f"{len(sections)} sections written, left out by the config: {on.skipped or 'none'}")
