"""
Overview of the peptide-protein graphs and the posteriors, per sample:
  graph_stats.tsv     size, ambiguity and connected components of each graph, posteriors per protein source
  graph_overview.png  (a) peptides by the number of proteins they map to, (b) proteins per connected
                      component, (c) posterior distribution of proteome, CARD and cRAP proteins
  bp_convergence.png  largest posterior change per belief-propagation iteration, per sample
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd

from amr_plotting import read_edges

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

edges = read_edges(snakemake.input.edges)
reports = {os.path.basename(p).replace("_final_amr_report.parquet", ""): pd.read_parquet(
    p, columns=["Protein_ID", "Posterior_Probability", "ARO_ID"]) for p in snakemake.input.reports}
samples = sorted(edges)
threshold = float(snakemake.params.threshold)

BINS = [(1, 1, "1"), (2, 2, "2"), (3, 5, "3-5"), (6, 20, "6-20"), (21, 10**9, ">20")]
SOURCES = {"proteome": "#0072B2", "CARD": "#E69F00", "cRAP": "#444444"}


def source(report):
    return np.where(report["ARO_ID"].notna(), "CARD",
                    np.where(report["Protein_ID"].str.startswith("cRAP_"), "cRAP", "proteome"))


stats, sharing, components, posteriors = [], {}, {}, []
for s in samples:
    e = edges[s]
    per_peptide = e.groupby("Peptide")["Protein_ID"].nunique()
    sharing[s] = [((per_peptide >= lo) & (per_peptide <= hi)).sum() for lo, hi, _ in BINS]
    G = nx.Graph()
    G.add_edges_from(zip("pep:" + e["Peptide"], "prot:" + e["Protein_ID"]))
    sizes = sorted((sum(n.startswith("prot:") for n in c) for c in nx.connected_components(G)), reverse=True)
    components[s] = sizes
    r = reports[s].assign(Source=source(reports[s]), Sample_ID=s)
    posteriors.append(r)
    row = {"Sample_ID": s, "peptides": len(per_peptide), "proteins": e["Protein_ID"].nunique(), "edges": len(e),
           "proteins_per_peptide": round(len(e) / max(len(per_peptide), 1), 2),
           "shared_peptides": int((per_peptide > 1).sum()), "components": len(sizes),
           "largest_component_proteins": sizes[0] if sizes else 0}
    for src in SOURCES:
        d = r[r["Source"] == src]["Posterior_Probability"]
        row[f"{src}_proteins"] = len(d)
        row[f"{src}_posterior_ge_{threshold}"] = int((d >= threshold).sum())
        row[f"{src}_median_posterior"] = round(float(d.median()), 3) if len(d) else np.nan
    stats.append(row)
pd.DataFrame(stats).to_csv(snakemake.output.stats, sep="\t", index=False)
posteriors = pd.concat(posteriors, ignore_index=True)

fig, axes = plt.subplots(1, 3, figsize=(16, max(4, 0.35 * len(samples) + 2.5)))

# (a) peptide ambiguity
ax = axes[0]
left = np.zeros(len(samples))
colours = plt.cm.viridis(np.linspace(0.1, 0.9, len(BINS)))
for k, (_, _, label) in enumerate(BINS):
    vals = np.array([sharing[s][k] for s in samples])
    ax.barh(samples, vals, left=left, color=colours[k], label=label)
    left += vals
ax.set_xlabel("Peptides")
ax.set_title("(a) Peptides by the number of proteins they map to", fontsize=10)
ax.legend(title="proteins", fontsize=7, title_fontsize=7, loc="lower right")
ax.invert_yaxis()

# (b) connected components
ax = axes[1]
for k, s in enumerate(samples):
    sizes = np.array(components[s])
    ax.scatter(sizes, np.full(len(sizes), k) + np.random.default_rng(k).uniform(-0.25, 0.25, len(sizes)),
               s=8, alpha=0.5, color="#444444")
ax.set_xscale("log")
ax.set_yticks(range(len(samples))); ax.set_yticklabels(samples)
ax.invert_yaxis()
ax.set_xlabel("Proteins per connected component (log)")
ax.set_title("(b) Connected components: proteins that compete for peptides", fontsize=10)

# (c) posterior distribution per protein source
ax = axes[2]
bins = np.linspace(0, 1, 21)
for src, colour in SOURCES.items():
    d = posteriors.loc[posteriors["Source"] == src, "Posterior_Probability"]
    if len(d):
        ax.hist(d, bins=bins, color=colour, alpha=0.55, label=f"{src} ({len(d)})", density=True)
ax.axvline(threshold, color="grey", linestyle=":", linewidth=1)
ax.set_xlabel("Posterior probability")
ax.set_ylabel("Density")
ax.set_title("(c) Posteriors by protein source, all samples", fontsize=10)
ax.legend(fontsize=7)

fig.tight_layout()
fig.savefig(snakemake.output.overview, dpi=200, bbox_inches="tight")
plt.close(fig)
print(pd.DataFrame(stats).to_string(index=False))


# Convergence of the belief propagation
fig, ax = plt.subplots(figsize=(7, 4))
tolerance = float(snakemake.params.tolerance)
for path in snakemake.input.convergence:
    s = os.path.basename(path).replace("_noisy_or_convergence.tsv", "")
    h = pd.read_csv(path, sep="\t")
    if len(h):
        converged = h["max_change"].iloc[-1] < tolerance
        ax.plot(h["iteration"], h["max_change"].clip(lower=1e-12), linewidth=1.2,
                label=f"{s} ({len(h)} it.{'' if converged else ', not converged'})")
ax.axhline(tolerance, color="grey", linestyle=":", linewidth=1, label="tolerance")
ax.set_yscale("log")
ax.set_xlabel("Iteration")
ax.set_ylabel("Largest change of a posterior")
ax.set_title("Belief propagation convergence per sample\n(plateaus or oscillation above the tolerance: "
             "increase damping or max_iterations)", fontsize=10)
ax.legend(fontsize=7)
fig.savefig(snakemake.output.convergence, dpi=200, bbox_inches="tight")
plt.close(fig)
