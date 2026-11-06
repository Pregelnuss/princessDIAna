"""
Visualisations restricted to the AMR gene families of interest from the config
(amr_visualization: families_of_interest). A protein belongs to a family if the CARD gene name or
AMR gene family matches one of its patterns (see amr_plotting.matches).

Outputs:
  foi_posterior_heatmap   family x sample: highest posterior of any protein of the family
  foi_isoform_heatmap     protein (isoform) x sample: posterior of every family member
  foi_peptide_evidence    per family and sample: peptides unique to one protein, shared only within the
                          family, or shared with proteins outside the family
  foi_detections          the numbers behind the plots, one row per family and sample
  factor_graphs/          local factor graph of the best protein per family and sample
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from amr_plotting import (assign_families, draw_local_factor_graph, local_factor_graph, parse_families,
                          read_edges, read_reports, sample_label, sample_order, slug)

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

threshold = float(snakemake.params.threshold)
max_isoforms = int(snakemake.params.max_isoforms)
groups = parse_families(snakemake.params.families)
group_labels = [label for label, _ in groups]
print(f"Families of interest: {groups}")


def placeholder(path, message):
    fig, ax = plt.subplots(figsize=(6, 2))
    ax.text(0.5, 0.5, message, ha="center", va="center")
    ax.axis("off")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def species_separators(ax, samples, horizontal=False):
    """Thin lines between the species blocks of the sample axis."""
    species = [sp for _, sp in samples]
    for i in range(1, len(species)):
        if species[i] != species[i - 1]:
            (ax.axhline if horizontal else ax.axvline)(i, color="black", linewidth=1.5)


###
### Data
###

master = pd.read_parquet(snakemake.input.master_report)
edges = read_edges(snakemake.input.edges)
reports = read_reports(snakemake.input.reports)

samples = sample_order(master) if not master.empty else []
# samples without any AMR protein still get a column
seen = {s for s, _ in samples}
samples += [(s, "unknown") for s in sorted(reports) if s not in seen]
columns = [sample_label(s, sp) for s, sp in samples]

foi = assign_families(master, groups)
print(f"{foi['Protein_ID'].nunique()} AMR proteins in {foi['Sample_ID'].nunique()} samples belong to a family of interest")
for label in group_labels:
    names = sorted(foi.loc[foi["Family_Group"] == label, "Gene_Name"].dropna().unique())
    print(f"  {label}: {len(names)} proteins {names[:15]}{' ...' if len(names) > 15 else ''}")


###
### Numbers per family and sample (also the basis of the peptide evidence plot)
###

rows = []
for sample, species in samples:
    sample_edges = edges.get(sample, pd.DataFrame(columns=["Peptide", "Protein_ID"]))
    proteins_per_peptide = sample_edges.groupby("Peptide")["Protein_ID"].agg(set)
    for label in group_labels:
        members = foi[(foi["Sample_ID"] == sample) & (foi["Family_Group"] == label)]
        member_ids = set(members["Protein_ID"])
        peptides = proteins_per_peptide[proteins_per_peptide.apply(lambda ps: bool(ps & member_ids))]
        unique = sum(len(ps) == 1 for ps in peptides)
        within = sum(len(ps) > 1 and ps <= member_ids for ps in peptides)
        best = members.sort_values("Posterior_Probability", ascending=False).head(1)
        rows.append({
            "Sample_ID": sample,
            "Species": species,
            "Family_Group": label,
            "Proteins_In_Graph": len(member_ids),
            f"Proteins_Posterior_GE_{threshold}": int((members["Posterior_Probability"] >= threshold).sum()),
            "Best_Protein": best["Protein_ID"].iloc[0] if len(best) else "",
            "Best_Gene": best["Gene_Name"].iloc[0] if len(best) else "",
            "Best_Posterior": float(best["Posterior_Probability"].iloc[0]) if len(best) else np.nan,
            "Peptides": len(peptides),
            "Peptides_Unique_To_One_Protein": unique,
            "Peptides_Shared_Within_Family": within,
            "Peptides_Shared_Outside_Family": len(peptides) - unique - within,
        })
detections = pd.DataFrame(rows)
detections.to_csv(snakemake.output.detections, sep="\t", index=False)


###
### 1. Family x sample posterior heatmap
###

if detections["Proteins_In_Graph"].sum() == 0:
    placeholder(snakemake.output.posterior_heatmap, "No protein of the families of interest was identified.")
else:
    detections["Column"] = [sample_label(s, sp) for s, sp in zip(detections["Sample_ID"], detections["Species"])]
    best = detections.pivot(index="Family_Group", columns="Column", values="Best_Posterior").reindex(index=group_labels, columns=columns)
    n_hc = detections.pivot(index="Family_Group", columns="Column", values=f"Proteins_Posterior_GE_{threshold}").reindex(index=group_labels, columns=columns)
    annot = best.round(2).astype(str).where(best.notna(), "") + np.where(n_hc.fillna(0) > 0, "\n(" + n_hc.fillna(0).astype(int).astype(str) + ")", "")

    fig, ax = plt.subplots(figsize=(max(6, 0.9 * len(columns) + 3), max(3, 0.6 * len(group_labels) + 2)))
    ax.set_facecolor("#e6e6e6")   # grey = no protein of the family identified
    sns.heatmap(best, mask=best.isna(), annot=annot, fmt="", cmap="viridis", vmin=0, vmax=1, linewidths=1,
                linecolor="white", cbar_kws={"label": "Highest posterior probability in the family"},
                annot_kws={"fontsize": 8}, ax=ax)
    species_separators(ax, samples)
    ax.set_title(f"AMR families of interest: highest posterior per sample\n"
                 f"(in brackets: proteins with posterior ≥ {threshold}; grey: no protein of the family identified)",
                 fontsize=11)
    ax.set_xlabel("Sample (species)")
    ax.set_ylabel("Family of interest")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    plt.setp(ax.get_yticklabels(), rotation=0)
    fig.savefig(snakemake.output.posterior_heatmap, dpi=300, bbox_inches="tight")
    plt.close(fig)


###
### 2. Isoform x sample posterior heatmap
###

if foi.empty:
    placeholder(snakemake.output.isoform_heatmap, "No protein of the families of interest was identified.")
else:
    iso = foi.copy()
    # the same gene name can occur for several CARD accessions: add the accession then
    dup = iso.groupby("Gene_Name")["Protein_ID"].transform("nunique") > 1
    iso["Isoform"] = np.where(dup, iso["Gene_Name"] + " [" + iso["Protein_ID"].astype(str) + "]", iso["Gene_Name"])
    iso["Column"] = [sample_label(s, sp) for s, sp in zip(iso["Sample_ID"], iso["full_species_name"].fillna("unknown"))]
    iso["Row"] = iso["Family_Group"] + " | " + iso["Isoform"]
    # per family the max_isoforms best isoforms: ranked within each sample by posterior, then unique and
    # all peptides, and taken in turn from the samples (rank 1 of every sample first), so a family found in
    # several samples shows the best isoform of each of them. Ties at P = 1 are common.
    ranked = iso.sort_values(["Posterior_Probability", "Proteotypic_Peptides", "Total_Peptides"], ascending=False)
    ranked["rank"] = ranked.groupby(["Family_Group", "Sample_ID"]).cumcount()
    best = ranked.sort_values("rank", kind="stable").drop_duplicates("Row")
    best["order"] = best["Family_Group"].map({g: i for i, g in enumerate(group_labels)})
    top = (best.groupby("Family_Group", sort=False).head(max_isoforms)
               .sort_values(["order", "rank"], kind="stable"))
    n_dropped = iso["Row"].nunique() - len(top)

    matrix = (iso[iso["Row"].isin(top["Row"])]
              .pivot_table(index="Row", columns="Column", values="Posterior_Probability", aggfunc="max")
              .reindex(index=top["Row"], columns=columns))
    fig, ax = plt.subplots(figsize=(max(6, 0.9 * len(columns) + 4), max(4, 0.28 * len(matrix) + 2)))
    ax.set_facecolor("#e6e6e6")
    sns.heatmap(matrix, mask=matrix.isna(), cmap="viridis", vmin=0, vmax=1, linewidths=0.5, linecolor="white",
                annot=matrix.round(2) if len(columns) <= 12 else False, fmt="", annot_kws={"fontsize": 6},
                cbar_kws={"label": "Posterior probability"}, ax=ax)
    species_separators(ax, samples)
    # lines between the families
    fam = top["Family_Group"].tolist()
    for i in range(1, len(fam)):
        if fam[i] != fam[i - 1]:
            ax.axhline(i, color="black", linewidth=1.5)
    note = f"; {n_dropped} further isoforms not shown" if n_dropped > 0 else ""
    ax.set_title(f"Isoforms of the families of interest (per family the {max_isoforms} best by posterior, "
                 f"then unique peptides{note})\n"
                 "grey: protein not in the peptide-protein graph of the sample", fontsize=11)
    ax.set_xlabel("Sample (species)")
    ax.set_ylabel("Family | protein")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    plt.setp(ax.get_yticklabels(), fontsize=7)
    fig.savefig(snakemake.output.isoform_heatmap, dpi=300, bbox_inches="tight")
    plt.close(fig)


###
### 3. Peptide evidence per family: unique / shared within the family / shared outside
###

with_peptides = detections[detections["Peptides"] > 0]
if with_peptides.empty:
    placeholder(snakemake.output.peptide_evidence, "No peptide of the families of interest was identified.")
else:
    labels_present = [g for g in group_labels if g in set(with_peptides["Family_Group"])]
    n_cols = min(3, len(labels_present))
    n_rows = int(np.ceil(len(labels_present) / n_cols))
    height = max(2.5, 0.35 * len(samples) + 1.2)
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(5 * n_cols, height * n_rows), squeeze=False)
    parts = [("Peptides_Unique_To_One_Protein", "unique to one protein", "#1b9e77"),
             ("Peptides_Shared_Within_Family", "shared within the family only", "#7570b3"),
             ("Peptides_Shared_Outside_Family", "shared with proteins outside the family", "#d95f02")]
    for ax, label in zip(axes.flat, labels_present):
        d = (detections[detections["Family_Group"] == label]
             .assign(Column=lambda x: [sample_label(s, sp) for s, sp in zip(x["Sample_ID"], x["Species"])])
             .set_index("Column").reindex(columns[::-1]))
        left = np.zeros(len(d))
        for col, name, colour in parts:
            ax.barh(d.index, d[col].fillna(0), left=left, color=colour, label=name)
            left += d[col].fillna(0).to_numpy()
        ax.set_title(label, fontsize=10)
        ax.set_xlabel("Identified peptides")
        ax.tick_params(axis="y", labelsize=7)
    for ax in list(axes.flat)[len(labels_present):]:
        ax.axis("off")
    handles, names = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, names, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.02), frameon=False)
    fig.suptitle("Peptide evidence of the families of interest", fontsize=12)
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    fig.savefig(snakemake.output.peptide_evidence, dpi=300, bbox_inches="tight")
    plt.close(fig)


###
### 4. Local factor graphs: best protein per family and sample
###

os.makedirs(snakemake.output.factor_graphs, exist_ok=True)
n_graphs = 0
for row in detections[detections["Proteins_In_Graph"] > 0].itertuples(index=False):
    posteriors, names = reports[row.Sample_ID]
    G, n_hidden = local_factor_graph(edges[row.Sample_ID], posteriors, names, row.Best_Protein,
                                     max_proteins=int(snakemake.params.max_graph_proteins))
    fig, ax = plt.subplots(figsize=(11, max(4, 0.3 * G.number_of_nodes())))
    draw_local_factor_graph(G, ax, f"{row.Family_Group}: {row.Best_Gene} in sample {row.Sample_ID} ({row.Species})", n_hidden)
    fig.savefig(os.path.join(snakemake.output.factor_graphs, f"{slug(row.Sample_ID)}__{slug(row.Family_Group)}.png"),
                dpi=200, bbox_inches="tight")
    plt.close(fig)
    n_graphs += 1
print(f"{n_graphs} local factor graphs written")
