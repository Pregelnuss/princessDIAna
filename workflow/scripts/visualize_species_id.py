"""
Plots of the species identification (Aim 1) and its agreement with the metadata.

Outputs:
  overview    per sample and method: specific peptides of the dominant taxon and the runner-up, the
              fraction of all species-specific peptides it holds, and whether the call is confident
  agreement   (metadata only) sample x method: inferred taxon, coloured by agreement with the metadata
              (agrees when one TaxID lies in the lineage of the other, as in summarize_species_id.py)
  mismatches  (metadata only) every disagreeing sample and method singled out: the top taxa of the sample
              with the inferred and the metadata taxon highlighted, and how much evidence the metadata taxon got
  mismatch_table (metadata only) the numbers behind it
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from plot_layout import plain_log_axis, thin_ticklabels
from taxonomy import Taxonomy

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

TOP = 8
out = snakemake.output
summary = pd.read_csv(snakemake.input.summary, sep="\t", dtype=str).fillna("")
for c in ["specific_peptides", "second_specific_peptides", "fraction_specific", "specific_peptides_total"]:
    summary[c] = pd.to_numeric(summary[c], errors="coerce").fillna(0)
summary["confident"] = summary["confident"].str.lower() == "true"
for c in ["metadata_taxid", "metadata_name", "agrees_with_metadata"]:   # absent when no sample is in the metadata
    if c not in summary.columns:
        summary[c] = ""
methods = sorted(summary["method"].unique())
samples = sorted(summary["sample"].unique())
taxa = {}
for path in snakemake.input.taxa:
    parts = path.split("/")
    taxa[(parts[-2], parts[-3])] = pd.read_csv(path, sep="\t", dtype={"taxid": str})   # (sample, method)


def placeholder(path, message):
    fig, ax = plt.subplots(figsize=(6, 2))
    ax.text(0.5, 0.5, message, ha="center", va="center")
    ax.axis("off")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


###
### 1. Overview: dominant taxon, runner-up and confidence
###

height = max(3, 0.32 * len(samples) + 1.8)
fig, axes = plt.subplots(1, len(methods), figsize=(7 * len(methods), height), squeeze=False, sharey=True)
for ax, method in zip(axes[0], methods):
    d = summary[summary["method"] == method].set_index("sample").reindex(samples)
    y = np.arange(len(samples))
    ax.barh(y, d["specific_peptides"].fillna(0).clip(lower=0.8),
            color=np.where(d["confident"].fillna(False), "#1b9e77", "#fc8d59"), height=0.6)
    ax.scatter(d["second_specific_peptides"].fillna(0).clip(lower=0.8), y, marker="|", s=160, color="black",
               zorder=3, label="runner-up")
    for yi, (_, r) in zip(y, d.iterrows()):
        if pd.isna(r["name"]):
            continue
        ax.text(max(r["specific_peptides"], 1) * 1.15, yi,
                f"{r['name']}  ({r['fraction_specific']:.0%}; 2nd: {r['second_name'] or '-'})",
                va="center", fontsize=7)
    ax.set_xscale("log")
    plain_log_axis(ax)
    ax.set_xlim(0.8, max(10, summary["specific_peptides"].max()) * 40)
    ax.set_yticks(y); ax.set_yticklabels(samples, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Species-specific peptides (log)")
    ax.set_title(f"{method}", fontsize=10)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
handles = [plt.Rectangle((0, 0), 1, 1, color="#1b9e77"), plt.Rectangle((0, 0), 1, 1, color="#fc8d59"),
           plt.Line2D([], [], color="black", marker="|", linestyle="", markersize=12)]
fig.legend(handles, ["confident", "not confident (min_specific_peptides / min_fraction)", "runner-up taxon"],
           loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02), fontsize=8)
fig.suptitle("Species identification (Aim 1): dominant taxon per sample; in brackets its share of all "
             "species-specific peptides and the runner-up", fontsize=10)
fig.tight_layout(rect=(0, 0.05, 1, 0.96))
for ax in axes[0]:
    thin_ticklabels(ax)   # neighbouring log tick labels must not overlap
fig.savefig(out.overview, dpi=200, bbox_inches="tight")
plt.close(fig)

if "agreement" not in out.keys():
    print("No metadata: overview only")
    sys.exit(0)


###
### 2. Agreement with the metadata
###

tax = Taxonomy(snakemake.input.nodes, snakemake.input.names, snakemake.input.merged)
summary["agree"] = summary["agrees_with_metadata"].str.lower().map({"true": True, "false": False})
colours = {True: "#1b9e77", False: "#d73027"}
fig, ax = plt.subplots(figsize=(3.2 * (len(methods) + 1) + 1, max(2.5, 0.32 * len(samples) + 1.6)))
for i, s in enumerate(samples):
    meta = summary.loc[summary["sample"] == s, "metadata_name"].iloc[0] or "(not in metadata)"
    ax.add_patch(plt.Rectangle((0, i), 1, 1, facecolor="#f2f2f2", edgecolor="white", linewidth=1.5))
    ax.text(0.5, i + 0.5, meta, ha="center", va="center", fontsize=7, style="italic")
    for j, m in enumerate(methods, start=1):
        r = summary[(summary["sample"] == s) & (summary["method"] == m)]
        if r.empty:
            continue
        r = r.iloc[0]
        colour = colours.get(r["agree"], "#bbbbbb")
        ax.add_patch(plt.Rectangle((j, i), 1, 1, facecolor=colour, edgecolor="white", linewidth=1.5))
        ax.text(j + 0.5, i + 0.5, r["name"] + ("" if r["confident"] else " (?)"), ha="center", va="center",
                fontsize=7, color="white" if r["agree"] in (True, False) else "black")
ax.set_xlim(0, len(methods) + 1); ax.set_ylim(len(samples), 0)
ax.set_xticks(np.arange(len(methods) + 1) + 0.5)
ax.set_xticklabels(["metadata"] + methods, fontsize=8)
ax.xaxis.tick_top()
ax.set_yticks(np.arange(len(samples)) + 0.5); ax.set_yticklabels(samples, fontsize=8)
ax.tick_params(length=0)
for side in ax.spines.values():
    side.set_visible(False)
n_checked = summary["agree"].notna().sum()
n_agree = int(summary["agree"].fillna(False).sum())
ax.set_title(f"Aim 1 against the metadata: {n_agree} of {n_checked} sample-method results agree\n"
             "green: agrees (same taxon or one in the lineage of the other), red: disagrees, grey: sample not in "
             "the metadata; (?): not confident", fontsize=9, pad=24)
fig.savefig(out.agreement, dpi=200, bbox_inches="tight")
plt.close(fig)


###
### 3. Disagreeing samples singled out
###

mism = summary[summary["agree"] == False]
rows = []
for r in mism.itertuples(index=False):
    t = taxa.get((r.sample, r.method), pd.DataFrame(columns=["taxid", "name", "specific_peptides", "all_peptides"]))
    t = t.reset_index(drop=True)
    t["rank_pos"] = np.arange(1, len(t) + 1)
    related = t["taxid"].map(lambda x: tax.related(x, r.metadata_taxid)) if len(t) else pd.Series(dtype=bool)
    meta_rows = t[related]
    rows.append({
        "sample": r.sample, "method": r.method,
        "inferred": r.name, "inferred_taxid": r.taxid, "inferred_specific_peptides": int(r.specific_peptides),
        "inferred_fraction": r.fraction_specific, "confident": r.confident,
        "metadata": r.metadata_name, "metadata_taxid": r.metadata_taxid,
        "metadata_specific_peptides": int(meta_rows["specific_peptides"].sum()) if len(meta_rows) else 0,
        "metadata_all_peptides": int(meta_rows["all_peptides"].sum()) if len(meta_rows) else 0,
        "metadata_best_rank": int(meta_rows["rank_pos"].min()) if len(meta_rows) else np.nan,
        "ratio_inferred_to_metadata": (r.specific_peptides / meta_rows["specific_peptides"].sum())
                                      if len(meta_rows) and meta_rows["specific_peptides"].sum() else np.inf,
    })
table = pd.DataFrame(rows, columns=["sample", "method", "inferred", "inferred_taxid", "inferred_specific_peptides",
                                    "inferred_fraction", "confident", "metadata", "metadata_taxid",
                                    "metadata_specific_peptides", "metadata_all_peptides", "metadata_best_rank",
                                    "ratio_inferred_to_metadata"])
table.to_csv(out.mismatch_table, sep="\t", index=False)

if table.empty:
    placeholder(out.mismatches, f"All {n_checked} sample-method results agree with the metadata."
                if n_checked else "No sample is listed in the metadata.")
    sys.exit(0)

n = len(table)
n_cols = min(3, n)
n_rows = int(np.ceil(n / n_cols))
fig, axes = plt.subplots(n_rows, n_cols, figsize=(5.5 * n_cols, 3.4 * n_rows), squeeze=False)
for ax, r in zip(axes.flat, table.itertuples(index=False)):
    t = taxa[(r.sample, r.method)].reset_index(drop=True)
    t["rank_pos"] = np.arange(1, len(t) + 1)
    is_meta = t["taxid"].map(lambda x: tax.related(x, r.metadata_taxid))
    show = pd.concat([t.head(TOP), t[is_meta & (t["rank_pos"] > TOP)].head(2)])
    meta_flag = show["taxid"].map(lambda x: tax.related(x, r.metadata_taxid))
    colour = np.where(show["taxid"] == r.inferred_taxid, "#d73027", np.where(meta_flag, "#1b9e77", "#bbbbbb"))
    y = np.arange(len(show))
    ax.barh(y, show["specific_peptides"].clip(lower=0.8), color=colour)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{k}. {nm}" for k, nm in zip(show["rank_pos"], show["name"])], fontsize=7)
    ax.invert_yaxis()
    ax.set_xscale("log")
    plain_log_axis(ax)
    ax.tick_params(axis="x", which="both", labelsize=7)
    ax.set_xlabel("Species-specific peptides (log)", fontsize=8)
    found = "not found" if np.isnan(r.metadata_best_rank) else f"rank {int(r.metadata_best_rank)}, {r.metadata_specific_peptides} specific peptides"
    ax.set_title(f"{r.sample} ({r.method})\ninferred {r.inferred} ({r.inferred_specific_peptides}"
                 f"{'' if r.confident else ', not confident'})\nmetadata {r.metadata}: {found}", fontsize=8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
for ax in list(axes.flat)[n:]:
    ax.axis("off")
handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in ["#d73027", "#1b9e77", "#bbbbbb"]]
fig.legend(handles, ["inferred taxon", "metadata taxon (or within its lineage)", "other taxa"], loc="lower center",
           ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02), fontsize=8)
fig.suptitle("Samples whose Aim 1 species disagrees with the metadata: top taxa by species-specific peptides",
             fontsize=10)
fig.tight_layout(rect=(0, 0.04, 1, 0.97))
for ax in list(axes.flat)[:n]:
    thin_ticklabels(ax)   # close tick values (e.g. 2, 3, 5 on a short log range) overlap otherwise
fig.savefig(out.mismatches, dpi=200, bbox_inches="tight")
plt.close(fig)
print(table.to_string(index=False))
