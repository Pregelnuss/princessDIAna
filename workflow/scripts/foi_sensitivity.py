"""
Robustness of the posteriors of the AMR families of interest to the Noisy-OR parameters: the inference
(loopy BP, noisy_or_bp.py) is run again on every sample's graph for each prior x leak probability of
the grid (amr_visualization: sensitivity), all other parameters as configured.

Outputs:
  tsv  highest posterior per family, sample, prior and leak
  png  heatmap: rows family | sample (families with a protein in the graph), columns prior / leak,
       colour the highest posterior in the family; the configured combination is framed
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from amr_plotting import assign_families, parse_families
from noisy_or_bp import noisy_or_bp

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

p = snakemake.params
groups = parse_families(p.families)
labels = [label for label, _ in groups]
priors, leaks = [float(x) for x in p.priors], [float(x) for x in p.leaks]
inf = p.inference
threshold = float(p.threshold)

rows = []
for edges_path, report_path in zip(snakemake.input.edges, snakemake.input.reports):
    sample = edges_path.split("/")[-1].replace("_edges.parquet", "")
    report = pd.read_parquet(report_path, columns=["Protein_ID", "Gene_Name", "AMR_Family", "ARO_ID"])
    members = assign_families(report[report["ARO_ID"].notna()], groups)[["Protein_ID", "Family_Group"]]
    if members.empty:
        continue
    edges = pd.read_parquet(edges_path)
    for prior in priors:
        for leak in leaks:
            result, history = noisy_or_bp(edges, prior, leak, float(inf["inhibition_probability"]), float(inf["damping"]),
                                          float(inf["tolerance"]), int(inf["max_iterations"]),
                                          bool(inf["group_indistinguishable"]), log=lambda *a: None)
            best = (members.merge(result[["Protein_ID", "Posterior_Probability"]], on="Protein_ID")
                           .groupby("Family_Group")["Posterior_Probability"].max())
            for family, value in best.items():
                rows.append({"Sample_ID": sample, "Family_Group": family, "prior": prior, "leak": leak,
                             "max_posterior": value, "iterations": len(history)})
            print(f"{sample} prior={prior} leak={leak}: {len(history)} iterations")

table = pd.DataFrame(rows, columns=["Sample_ID", "Family_Group", "prior", "leak", "max_posterior", "iterations"])
table.to_csv(snakemake.output.tsv, sep="\t", index=False)

if table.empty:
    fig, ax = plt.subplots(figsize=(6, 2))
    ax.text(0.5, 0.5, "No protein of the families of interest in any graph.", ha="center", va="center")
    ax.axis("off")
    fig.savefig(snakemake.output.png, dpi=150, bbox_inches="tight")
    plt.close(fig)
    sys.exit(0)

table["Row"] = table["Family_Group"] + " | " + table["Sample_ID"]
table["Col"] = [f"prior {a:g}\nleak {b:g}" for a, b in zip(table["prior"], table["leak"])]
col_order = [f"prior {a:g}\nleak {b:g}" for a in priors for b in leaks]
row_order = sorted(table["Row"].unique(), key=lambda r: (labels.index(r.split(" | ")[0]), r))
matrix = table.pivot(index="Row", columns="Col", values="max_posterior").reindex(index=row_order, columns=col_order)

fig, ax = plt.subplots(figsize=(max(7, 0.75 * len(col_order) + 4), max(3, 0.3 * len(matrix) + 2)))
sns.heatmap(matrix, cmap="viridis", vmin=0, vmax=1, annot=matrix.round(2), fmt="", annot_kws={"fontsize": 6},
            linewidths=0.5, linecolor="white", cbar_kws={"label": "Highest posterior in the family"}, ax=ax)
# configured combination
conf = f"prior {float(inf['prior']):g}\nleak {float(inf['leak_probability']):g}"
if conf in col_order:
    j = col_order.index(conf)
    ax.add_patch(plt.Rectangle((j, 0), 1, len(matrix), fill=False, edgecolor="#0072B2", linewidth=2))
fams = [r.split(" | ")[0] for r in row_order]
for i in range(1, len(fams)):
    if fams[i] != fams[i - 1]:
        ax.axhline(i, color="black", linewidth=1)
ax.set_title("Families of interest: highest posterior over the Noisy-OR prior and leak probability\n"
             f"(blue frame: configured values; a call is robust if it stays on one side of {threshold} along the row)",
             fontsize=10)
ax.set_xlabel("")
ax.set_ylabel("Family | sample")
plt.setp(ax.get_xticklabels(), rotation=0, fontsize=7)
plt.setp(ax.get_yticklabels(), fontsize=7)
fig.savefig(snakemake.output.png, dpi=200, bbox_inches="tight")
plt.close(fig)
print("Sensitivity written")
