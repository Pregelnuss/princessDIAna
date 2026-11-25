"""
Family and variant calls of every sample (see amr_families.py for the rules), per CARD AMR gene family.
CARD lists several families for some proteins ("Van ligase;glycopeptide resistance gene cluster"); such a
protein counts for each of them.

Input:  edges and final AMR report of every sample, species per sample
Output: inference/family_calls.tsv, one row per sample and CARD family with a protein in the graph
"""
import os
import sys

import pandas as pd

from amr_families import OUTPUT_COLUMNS, family_calls

sys.stderr = sys.stdout = open(snakemake.log[0], "w")
p = snakemake.params
species = pd.read_csv(snakemake.input.species, sep="\t", dtype=str).fillna("")
species = dict(zip(species["Sample_ID"], species["full_species_name"]))

tables = []
for edges_path, report_path in zip(snakemake.input.edges, snakemake.input.reports):
    sample = os.path.basename(edges_path).replace("_edges.parquet", "")
    report = pd.read_parquet(report_path)
    if "Group_ID" not in report.columns:      # noisy_or: legacy has no groups: every protein is its own group
        report["Group_ID"] = report["Protein_ID"]
    report["Group_ID"] = report["Group_ID"].fillna(report["Protein_ID"])
    card = report[report["ARO_ID"].notna()]
    family_of = (card.assign(Family=card["AMR_Family"].fillna("unknown").str.split(";"))
                     .explode("Family")[["Protein_ID", "Family"]])
    family_of["Family"] = family_of["Family"].str.strip()
    names = dict(zip(card["Protein_ID"], card["Gene_Name"].fillna(card["Protein_ID"])))
    calls = family_calls(pd.read_parquet(edges_path), report, family_of, names, set(card["Protein_ID"]),
                         crap_prefix=p.crap_prefix, threshold=float(p.threshold),
                         confident_pep=float(p.settings["confident_pep"]),
                         min_coherent_peptides=int(p.settings["min_coherent_peptides"]),
                         homolog_min_peptides=int(p.settings["homolog_min_peptides"]),
                         homolog_min_shared=float(p.settings["homolog_min_shared"]),
                         catch_all=p.settings.get("catch_all_families", ["without subfamily"]))
    calls.insert(0, "Species", species.get(sample, ""))
    calls.insert(0, "Sample_ID", sample)
    tables.append(calls)
    called = calls[calls["Family_Call"]]
    print(f"{sample}: {len(calls)} CARD families in the graph, {len(called)} called: "
          + "; ".join(f"{f} [{v or s}]" for f, v, s in zip(called["Family"], called["Variant_Call"], called["Variant_Status"])))

out = pd.concat(tables, ignore_index=True) if tables else pd.DataFrame(columns=["Sample_ID", "Species", *OUTPUT_COLUMNS])
out = out.sort_values(["Sample_ID", "Family_Call", "Family_Posterior"], ascending=[True, False, False])
out.to_csv(snakemake.output.calls, sep="\t", index=False)
