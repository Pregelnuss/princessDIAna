"""
Overview plots of all AMR (CARD) proteins of all samples.

A detection is a group of indistinguishable proteins (same identified peptides, one node in the
inference, Group_ID) with a posterior >= threshold. Counting groups instead of CARD entries keeps
families with many near-identical isoforms (OXA-51-like, CTX-M, TEM) from dominating the counts.

Outputs:
  heatmap_per_sample          CARD AMR gene family x sample: highest posterior, number of detected groups
  isoform_heatmap_per_sample  the 50 best groups x sample: posterior (label: gene, + indistinguishable members)
  mechanism                   CARD resistance mechanism x sample: number of detected gene families
  drug_class                  CARD drug class x sample: number of detected gene families conferring it
  posterior_vs_peptides       posterior against peptide evidence of every AMR group, per sample
  factor_graph                local factor graph of the most ambiguous detected AMR protein
  detections_table            all detected groups per sample (TSV)
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from amr_plotting import (draw_local_factor_graph, local_factor_graph, read_edges, read_reports, sample_label,
                          sample_order, shorten)
from plot_layout import sample_heatmap

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

threshold = float(snakemake.params.threshold)
vertical_from = int(snakemake.params.vertical_from_samples)
out = snakemake.output


def placeholder(path, message):
    fig, ax = plt.subplots(figsize=(6, 2))
    ax.text(0.5, 0.5, message, ha="center", va="center")
    ax.axis("off")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def explode(df, column):
    """CARD lists several drug classes / mechanisms separated by ';'."""
    d = df.assign(**{column: df[column].fillna("unknown").astype(str).str.split(";")}).explode(column)
    d[column] = d[column].str.strip().replace("", "unknown")
    return d


###
### Data
###

master = pd.read_parquet(snakemake.input.master_report)
for col, default in [("Group_ID", None), ("Group_Size", 1)]:
    if col not in master.columns:   # reports made without grouping: every protein is its own group
        master[col] = master["Protein_ID"] if default is None else default
master["Group_ID"] = master["Group_ID"].fillna(master["Protein_ID"])
master["full_species_name"] = master["full_species_name"].fillna("unknown")
master["AMR_Family"] = master["AMR_Family"].fillna("unknown")
for c in ["Total_Peptides", "Proteotypic_Peptides"]:
    master[c] = pd.to_numeric(master[c], errors="coerce").fillna(0)

reports = read_reports(snakemake.input.reports)
samples = sample_order(master) if not master.empty else []
seen = {s for s, _ in samples}
samples += [(s, "unknown") for s in sorted(reports) if s not in seen]
columns = [sample_label(s, sp) for s, sp in samples]
master["Column"] = [sample_label(s, sp) for s, sp in zip(master["Sample_ID"], master["full_species_name"])]

# one row per group and sample: the representative (Group_ID itself if it is a CARD protein)
groups = (master.assign(is_rep=master["Protein_ID"] == master["Group_ID"])
                .sort_values(["is_rep", "Total_Peptides"], ascending=False)
                .drop_duplicates(["Sample_ID", "Group_ID"]))
members = master.groupby(["Sample_ID", "Group_ID"])["Gene_Name"].agg(lambda g: ";".join(sorted(set(g.dropna()))))
groups = groups.merge(members.rename("Members").reset_index(), on=["Sample_ID", "Group_ID"])
groups["n_members"] = groups["Members"].str.count(";") + 1
detected = groups[groups["Posterior_Probability"] >= threshold]
print(f"{len(master)} AMR protein rows, {len(groups)} groups, {len(detected)} groups with P >= {threshold}")

table = detected[["Sample_ID", "full_species_name", "AMR_Family", "AMR_Class", "Drug_Class", "Group_ID",
                  "Gene_Name", "n_members", "Members", "Posterior_Probability", "Total_Peptides",
                  "Proteotypic_Peptides"]].rename(columns={"Gene_Name": "Representative", "n_members": "Group_Size",
                                                           "AMR_Class": "Resistance_Mechanism"})
table.sort_values(["Sample_ID", "AMR_Family", "Posterior_Probability"], ascending=[True, True, False]).to_csv(
    out.detections_table, sep="\t", index=False)


###
### 1. Gene family x sample: highest posterior, number of detected groups
###

fam_best = master.pivot_table(index="AMR_Family", columns="Column", values="Posterior_Probability", aggfunc="max")
# all CARD proteins of a detected group count for their own family (a group can span families)
high = master[master["Posterior_Probability"] >= threshold]
fam_n = high.pivot_table(index="AMR_Family", columns="Column", values="Group_ID", aggfunc="nunique")
rows = fam_n.index[fam_n.fillna(0).sum(axis=1) > 0] if not fam_n.empty else []
if len(rows) == 0:
    placeholder(out.heatmap_per_sample, f"No AMR gene family with a posterior >= {threshold}.")
else:
    # families detected in most samples first
    order = fam_n.loc[rows].notna().sum(axis=1).sort_values(ascending=False, kind="stable").index
    best = fam_best.reindex(index=order, columns=columns)
    n = fam_n.reindex(index=order, columns=columns)
    annot = best.round(2).astype(str).where(best.notna(), "") + np.where(n.fillna(0) > 0, " (" + n.fillna(0).astype(int).astype(str) + ")", "")
    best.index = [shorten(i, 70) for i in best.index]
    sample_heatmap(out.heatmap_per_sample, best, samples, annot=annot, vertical_from_samples=vertical_from, sample_width=0.9,
                   feature_height=0.32, label_width=6, feature_fontsize=7, annot_fontsize=7, linewidths=0.5,
                   title=f"CARD AMR gene families with a posterior ≥ {threshold} in at least one sample\n"
                         "cell: highest posterior (detected groups of indistinguishable proteins); grey: not in the graph",
                   feature_label="CARD AMR gene family", cmap="viridis", vmin=0, vmax=1,
                   cbar_kws={"label": "Highest posterior in the family"})


###
### 2. The 50 best groups x sample
###

if detected.empty:
    placeholder(out.isoform_heatmap_per_sample, f"No AMR protein with a posterior >= {threshold}.")
else:
    g = groups.copy()
    g["Row"] = g["Gene_Name"].fillna(g["Group_ID"]) + np.where(g["n_members"] > 1, " (+" + (g["n_members"] - 1).astype(str) + ")", "")
    ranking = (g[g["Posterior_Probability"] >= threshold]
               .groupby("Row").agg(p=("Posterior_Probability", "max"), pep=("Proteotypic_Peptides", "max"),
                                   tot=("Total_Peptides", "max"), fam=("AMR_Family", "first"))
               .sort_values(["p", "pep", "tot"], ascending=False).head(50))
    ranking = ranking.sort_values(["fam", "p"], ascending=[True, False])
    matrix = (g[g["Row"].isin(ranking.index)].pivot_table(index="Row", columns="Column", values="Posterior_Probability", aggfunc="max")
              .reindex(index=ranking.index, columns=columns))
    fams = ranking["fam"].tolist()
    sample_heatmap(out.isoform_heatmap_per_sample, matrix, samples,
                   annot=matrix.round(2) if len(columns) <= 12 else False, vertical_from_samples=vertical_from, sample_width=0.9,
                   feature_height=0.32, label_width=3, feature_fontsize=7, annot_fontsize=6, linewidths=0.5,
                   feature_breaks=[i for i in range(1, len(fams)) if fams[i] != fams[i - 1]],
                   title="The 50 best detected protein groups (sorted by gene family)\n"
                         "(+n): further CARD proteins with exactly the same peptides; grey: not in the graph",
                   feature_label="Protein group", cmap="viridis", vmin=0, vmax=1,
                   cbar_kws={"label": "Posterior probability"})


###
### 3. + 4. Resistance mechanism and drug class x sample: number of detected gene families
###

def family_count_heatmap(column, path, ylabel, title):
    d = explode(high, column)
    counts = d.pivot_table(index=column, columns="Column", values="AMR_Family", aggfunc="nunique")
    if counts.empty:
        placeholder(path, f"No AMR protein with a posterior >= {threshold}.")
        return
    counts = counts.reindex(columns=columns)
    counts = counts.loc[counts.fillna(0).sum(axis=1).sort_values(ascending=False).index]
    sample_heatmap(path, counts, samples, vertical_from_samples=vertical_from, sample_width=0.9, feature_height=0.32,
                   label_width=3.5, annot_fontsize=7, linewidths=0.5, facecolor="#f4f4f4",
                   annot=counts.fillna(0).astype(int).astype(str).where(counts.notna(), ""),
                   title=title, feature_label=ylabel, cmap="YlOrRd",
                   cbar_kws={"label": "Detected CARD AMR gene families"})


family_count_heatmap("Drug_Class", out.drug_class, "CARD drug class",
                     f"Drug classes: number of detected AMR gene families (posterior ≥ {threshold}) that confer\n"
                     "resistance to the class; a family with several classes counts for each")
family_count_heatmap("AMR_Class", out.mechanism, "CARD resistance mechanism",
                     f"Resistance mechanisms: number of detected AMR gene families (posterior ≥ {threshold})")


###
### 5. Posterior against peptide evidence
###

if groups.empty:
    placeholder(out.posterior_vs_peptides, "No AMR protein in the graphs.")
else:
    n = len(samples)
    n_cols = min(4, n)
    n_rows = int(np.ceil(n / n_cols))
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(4 * n_cols, 3.4 * n_rows), squeeze=False, sharey=True)
    rng = np.random.default_rng(0)
    for ax, (s, sp) in zip(axes.flat, samples):
        d = groups[groups["Sample_ID"] == s]
        x = d["Total_Peptides"] * np.exp(rng.uniform(-0.12, 0.12, len(d)))
        unique = d["Proteotypic_Peptides"] > 0
        ax.scatter(x[~unique], d.loc[~unique, "Posterior_Probability"], s=10, alpha=0.6, color="#d95f02",
                   label="shared peptides only")
        ax.scatter(x[unique], d.loc[unique, "Posterior_Probability"], s=10, alpha=0.6, color="#1b9e77",
                   label="≥ 1 peptide unique to the protein")
        ax.axhline(threshold, color="grey", linestyle=":", linewidth=1)
        ax.set_xscale("log")
        ax.set_title(sample_label(s, sp), fontsize=9)
        ax.set_xlabel("Identified peptides of the protein (log)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Posterior probability")
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.03))
    fig.suptitle("AMR protein groups: posterior against peptide evidence (one point per group)", fontsize=11)
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    fig.savefig(out.posterior_vs_peptides, dpi=200, bbox_inches="tight")
    plt.close(fig)


###
### 6. Local factor graph of the most ambiguous detected AMR protein
###

cand = master[master["Posterior_Probability"] >= threshold]
cand = cand if not cand.empty else master
if cand.empty:
    placeholder(out.factor_graph, "No AMR protein for the factor graph.")
else:
    cand = cand.assign(Shared=cand["Total_Peptides"] - cand["Proteotypic_Peptides"])
    target = cand.sort_values(["Shared", "Posterior_Probability"], ascending=False).iloc[0]
    edges = read_edges(snakemake.input.edges)
    posteriors, names = reports[target["Sample_ID"]]
    G, n_hidden = local_factor_graph(edges[target["Sample_ID"]], posteriors, names, target["Protein_ID"])
    fig, ax = plt.subplots(figsize=(11, max(5, 0.35 * G.number_of_nodes())))
    draw_local_factor_graph(G, ax, f"Local factor graph: {target['Gene_Name']} ({target['Protein_ID']}) "
                                   f"in sample {target['Sample_ID']}", n_hidden)
    fig.savefig(out.factor_graph, dpi=200, bbox_inches="tight")
    plt.close(fig)

print("AMR overview plots written")
