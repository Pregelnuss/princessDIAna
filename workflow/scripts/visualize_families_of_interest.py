"""
Visualisations restricted to the AMR gene families of interest from the config
(amr_visualization: families_of_interest). A protein belongs to a family if the CARD gene name or
AMR gene family matches one of its patterns (see amr_plotting.matches).

Outputs:
  foi_posterior_heatmap   family x sample: highest posterior of any protein of the family
  foi_isoform_heatmap     protein (isoform) x sample: posterior of every family member
  foi_peptide_evidence    per family and sample: peptides unique to one protein, shared only within the
                          family, or shared with proteins outside the family
  foi_isoform_resolution  per family and sample: proteins and groups tied with the best posterior
  foi_abundance           per family and sample: share of the sample's peptide intensity
  foi_detections          the numbers behind the plots, one row per family and sample
  factor_graphs/          local factor graph of the best protein per family and sample
  coverage/               peptides of the best protein along its sequence, with the positions in which
                          the tied and the other isoforms of the family differ from it
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import pandas as pd
import seaborn as sns

from amr_plotting import (assign_families, draw_local_factor_graph, local_factor_graph, parse_families,
                          read_edges, read_reports, sample_label, sample_order, slug)
from protein_ids import accession

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

threshold = float(snakemake.params.threshold)
max_isoforms = int(snakemake.params.max_isoforms)
TIE = 0.01   # posteriors within this distance of the best count as tied
residue_table = str.maketrans({pair[0]: pair[1] for pair in (snakemake.params.equivalent_residues or [])})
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

if "Group_ID" not in master.columns:
    master["Group_ID"] = master["Protein_ID"]
master["Group_ID"] = master["Group_ID"].fillna(master["Protein_ID"])
foi = assign_families(master, groups)
print(f"{foi['Protein_ID'].nunique()} AMR proteins in {foi['Sample_ID'].nunique()} samples belong to a family of interest")
for label in group_labels:
    names = sorted(foi.loc[foi["Family_Group"] == label, "Gene_Name"].dropna().unique())
    print(f"  {label}: {len(names)} proteins {names[:15]}{' ...' if len(names) > 15 else ''}")


###
### Numbers per family and sample (also the basis of the peptide evidence plot)
###

rows = []
tied_members = {}   # (sample, family) -> Protein_IDs tied with the best one
for sample, species in samples:
    sample_edges = edges.get(sample, pd.DataFrame(columns=["Peptide", "Protein_ID", "Intensity"]))
    proteins_per_peptide = sample_edges.groupby("Peptide")["Protein_ID"].agg(set)
    # Intensity is the peptide's summed precursor quantity, repeated on each of its edges
    peptide_intensity = sample_edges.groupby("Peptide")["Intensity"].max() if len(sample_edges) else pd.Series(dtype=float)
    total_intensity = float(peptide_intensity.sum())
    for label in group_labels:
        members = foi[(foi["Sample_ID"] == sample) & (foi["Family_Group"] == label)]
        member_ids = set(members["Protein_ID"])
        peptides = proteins_per_peptide[proteins_per_peptide.apply(lambda ps: bool(ps & member_ids))]
        unique = sum(len(ps) == 1 for ps in peptides)
        within = sum(len(ps) > 1 and ps <= member_ids for ps in peptides)
        best = members.sort_values("Posterior_Probability", ascending=False).head(1)
        # tied: as good as the best protein and competing for its peptides (other genes of the family that
        # are present as well, e.g. OXA-23 next to OXA-51-like, do not make the best one ambiguous)
        if len(members):
            best_peptides = set(sample_edges.loc[sample_edges["Protein_ID"] == best["Protein_ID"].iloc[0], "Peptide"])
            competing = set(sample_edges.loc[sample_edges["Peptide"].isin(best_peptides), "Protein_ID"])
            tied = members[(members["Posterior_Probability"] >= members["Posterior_Probability"].max() - TIE)
                           & members["Protein_ID"].isin(competing)]
        else:
            tied = members
        tied_members[(sample, label)] = list(tied["Protein_ID"])
        specific = [p for p, ps in peptides.items() if ps <= member_ids]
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
            "Tied_Proteins": len(tied),
            "Tied_Groups": tied["Group_ID"].nunique(),
            "Family_Specific_Intensity_Share": float(peptide_intensity.reindex(specific).sum()) / total_intensity
                                              if total_intensity and specific else 0.0,
        })
detections = pd.DataFrame(rows)
detections["Column"] = [sample_label(s, sp) for s, sp in zip(detections["Sample_ID"], detections["Species"])]


###
### 1. Family x sample posterior heatmap
###

if detections["Proteins_In_Graph"].sum() == 0:
    placeholder(snakemake.output.posterior_heatmap, "No protein of the families of interest was identified.")
else:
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


###
### 5. Isoform resolution: proteins and groups tied with the best posterior
###

def family_sample_heatmap(values, annot, path, title, cbar_label, cmap, norm):
    fig, ax = plt.subplots(figsize=(max(6, 0.9 * len(columns) + 3), max(3, 0.6 * len(group_labels) + 2)))
    ax.set_facecolor("#e6e6e6")
    sns.heatmap(values, mask=values.isna(), annot=annot, fmt="", cmap=cmap, norm=norm, linewidths=1,
                linecolor="white", annot_kws={"fontsize": 8}, cbar_kws={"label": cbar_label}, ax=ax)
    species_separators(ax, samples)
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("Sample (species)")
    ax.set_ylabel("Family of interest")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    plt.setp(ax.get_yticklabels(), rotation=0)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


present = detections[detections["Best_Posterior"] >= threshold]
if present.empty:
    placeholder(snakemake.output.resolution, f"No family of interest with a posterior >= {threshold}.")
else:
    def pivot(col):
        return present.pivot(index="Family_Group", columns="Column", values=col).reindex(index=group_labels, columns=columns)
    tp, tg = pivot("Tied_Proteins"), pivot("Tied_Groups")
    annot = tp.fillna(0).astype(int).astype(str) + "\n(" + tg.fillna(0).astype(int).astype(str) + ")"
    annot = annot.where(tp.notna(), "")
    family_sample_heatmap(tp, annot, snakemake.output.resolution,
                          f"Isoform resolution of the detected families (best posterior ≥ {threshold}):\n"
                          f"CARD proteins (groups) within {TIE} of the best posterior that share peptides with the best protein; "
                          "1 = resolved", "Tied proteins (log)", "RdYlGn_r",
                          LogNorm(vmin=1, vmax=max(2, float(tp.max().max()))))


###
### 6. Abundance: share of the sample's peptide intensity
###

share = detections.pivot(index="Family_Group", columns="Column", values="Family_Specific_Intensity_Share").reindex(index=group_labels, columns=columns)
share = share.where(share > 0) * 100
if share.isna().all().all():
    placeholder(snakemake.output.abundance, "No family-specific peptide of the families of interest was identified.")
else:
    annot = share.apply(lambda c: c.map(lambda v: "" if pd.isna(v) else (f"{v:.2g}%" if v >= 0.01 else f"{v:.1e}%")))
    family_sample_heatmap(share, annot, snakemake.output.abundance,
                          "Abundance: intensity of the family-specific peptides (unique or shared only within the family)\n"
                          "as % of the summed intensity of all identified peptides of the sample; grey: none",
                          "% of the sample's peptide intensity (log)", "magma_r",
                          LogNorm(vmin=float(share.min().min()), vmax=max(float(share.max().max()), float(share.min().min()) * 10)))


###
### 7. Peptide coverage of the best protein and the positions that tell the isoforms apart
###

from Bio import Align
from Bio.Align import substitution_matrices

aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score, aligner.extend_gap_score = -10, -0.5


def read_fasta(path):
    seqs, acc, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if acc:
                    seqs[acc] = "".join(buf)
                acc, buf = accession(line[1:].split()[0]), []
            else:
                buf.append(line.strip())
    if acc:
        seqs[acc] = "".join(buf)
    return seqs


def differing_positions(ref, other):
    """Positions of ref (0-based) where other differs: substitutions, deletions, and insertions next to them."""
    if other == ref:
        return set()
    if len(other) == len(ref) and sum(a != b for a, b in zip(ref, other)) < 0.2 * len(ref):
        return {i for i, (a, b) in enumerate(zip(ref, other)) if a != b}
    aln = aligner.align(ref, other)[0]
    diff, covered = set(), set()
    prev_r = prev_o = 0
    for (rs, re_), (os_, oe) in zip(*aln.aligned):
        if os_ > prev_o and rs > 0:          # insertion in other before this block
            diff.add(min(rs, len(ref) - 1))
        diff.update(range(prev_r, rs))       # ref residues missing in other
        for k in range(re_ - rs):
            covered.add(rs + k)
            if ref[rs + k] != other[os_ + k]:
                diff.add(rs + k)
        prev_r, prev_o = re_, oe
    diff.update(range(prev_r, len(ref)))
    return diff


os.makedirs(snakemake.output.coverage, exist_ok=True)
card = read_fasta(snakemake.input.card_fasta)
cov_rows = []
for row in detections[detections["Proteins_In_Graph"] > 0].itertuples(index=False):
    ref = card.get(accession(row.Best_Protein))
    if not ref:
        print(f"coverage: no sequence for {row.Best_Protein}")
        continue
    norm_ref = ref.translate(residue_table)
    e = edges[row.Sample_ID]
    proteins_per_peptide = e.groupby("Peptide")["Protein_ID"].agg(set)
    member_ids = set(foi.loc[(foi["Sample_ID"] == row.Sample_ID) & (foi["Family_Group"] == row.Family_Group), "Protein_ID"])
    tied = [p for p in tied_members[(row.Sample_ID, row.Family_Group)] if p != row.Best_Protein]
    others = [p for p in member_ids if p not in tied and p != row.Best_Protein]
    var_tied = set().union(*[differing_positions(norm_ref, card[accession(p)].translate(residue_table))
                             for p in tied if accession(p) in card]) if tied else set()
    var_other = set().union(*[differing_positions(norm_ref, card[accession(p)].translate(residue_table))
                              for p in others if accession(p) in card]) if others else set()

    spans = []
    for pep in e.loc[e["Protein_ID"] == row.Best_Protein, "Peptide"].unique():
        ps = proteins_per_peptide[pep]
        kind = "unique" if len(ps) == 1 else ("within" if ps <= member_ids else "outside")
        n = pep.translate(residue_table)
        start = norm_ref.find(n)
        while start >= 0:
            spans.append((start, start + len(n), kind))
            start = norm_ref.find(n, start + 1)
    covered = set().union(*[range(a, b) for a, b, _ in spans]) if spans else set()
    cov_rows.append({"Sample_ID": row.Sample_ID, "Family_Group": row.Family_Group,
                     "Sequence_Coverage": len(covered) / len(ref),
                     "Positions_Differing_In_Tied": len(var_tied),
                     "Of_Them_Covered": len(var_tied & covered),
                     "Positions_Differing_In_Other_Members": len(var_other),
                     "Of_Them_Covered_Other": len(var_other & covered)})

    # greedy packing of the peptides into rows
    spans.sort()
    lanes = []
    placed = []
    for a, b, kind in spans:
        lane = next((i for i, end in enumerate(lanes) if end <= a), None)
        if lane is None:
            lanes.append(b)
            lane = len(lanes) - 1
        else:
            lanes[lane] = b
        placed.append((a, b, kind, lane))
    n_lanes = max(1, len(lanes))
    fig, ax = plt.subplots(figsize=(12, 1.8 + 0.18 * n_lanes))
    colours = {"unique": "#1b9e77", "within": "#7570b3", "outside": "#d95f02"}
    for a, b, kind, lane in placed:
        ax.barh(-lane, b - a, left=a, height=0.7, color=colours[kind])
    ax.vlines(sorted(var_other), 1.3, 2.0, color="#999999", linewidth=1)
    ax.vlines(sorted(var_tied), 2.3, 3.0, color="#d73027", linewidth=1.2)
    for x in sorted(var_tied & covered):
        ax.axvline(x, color="#d73027", linewidth=0.5, alpha=0.4, ymax=0.85)
    ax.set_yticks([2.65, 1.65]); ax.set_yticklabels([f"differs in tied isoforms ({len(tied)})",
                                                     f"differs in other members ({len(others)})"], fontsize=8)
    ax.set_xlim(0, len(ref)); ax.set_ylim(-n_lanes, 3.3)
    ax.set_xlabel(f"Position in {row.Best_Gene} ({row.Best_Protein}, {len(ref)} aa)")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in colours.values()]
    ax.legend(handles, ["peptide unique to the protein", "shared within the family", "shared outside the family"],
              fontsize=7, loc="lower right", bbox_to_anchor=(1, 1.0), ncol=3, frameon=False)
    ax.set_title(f"{row.Family_Group}: {row.Best_Gene} in {row.Sample_ID} ({row.Species}), P = {row.Best_Posterior:.2f}. "
                 f"Coverage {len(covered) / len(ref):.0%}; {len(var_tied & covered)} of {len(var_tied)} positions "
                 "that distinguish it from the tied isoforms are covered", fontsize=9, loc="left", pad=18)
    fig.savefig(os.path.join(snakemake.output.coverage, f"{slug(row.Sample_ID)}__{slug(row.Family_Group)}.png"),
                dpi=200, bbox_inches="tight")
    plt.close(fig)
print(f"{len(cov_rows)} coverage plots written")

if cov_rows:
    detections = detections.merge(pd.DataFrame(cov_rows), on=["Sample_ID", "Family_Group"], how="left")
detections.drop(columns="Column").to_csv(snakemake.output.detections, sep="\t", index=False)
