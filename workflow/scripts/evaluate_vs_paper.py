"""
Comparison with the original study (Blumenscheit et al. 2026, Mol Cell Proteomics 25(4) 101539) on the
samples of this run and the 29 AMR gene families of the study.

Truth (PCR/NGS) and the study's own MS result per sample and family come from supplementary table S9
(True/False positive/negative), the sequence variants from table S8. Three calls per sample and family:
  paper         the study's MS result (rawDIAtect: >= 3 family-specific peptides, reduced CARD database)
  conventional  the same rule on this pipeline's DIA-NN search: peptides whose proteins all belong to the
                family, at least min_family_peptides of them
  noisy_or      the highest posterior of any protein of the family >= posterior_threshold
Variants: the study's variant(s), the variant(s) with the most peptides (conventional) and with the highest
posterior (noisy_or) are compared with the PCR variant. As in the study ("NDM-1;NDM-5;NDM-7" counts as
correct), a call is correct when the PCR variant is among the reported best variants; how many variants
are reported (ties, groups of indistinguishable proteins) is the resolution.
"""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from amr_plotting import assign_families, parse_families, read_edges

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

threshold = float(snakemake.params.threshold)
min_peptides = int(snakemake.params.min_family_peptides)
groups = parse_families([{k: v} for k, v in snakemake.params.families.items()])
families = [label for label, _ in groups]
METHODS = ["paper", "conventional", "noisy_or"]
METHOD_LABEL = {"paper": "Paper (rawDIAtect)", "conventional": f"Conventional (≥{min_peptides} family peptides)",
                "noisy_or": f"Noisy-OR (P ≥ {threshold})"}
out = snakemake.output
os.makedirs(os.path.dirname(out.family_calls), exist_ok=True)


###
### Truth and the study's results
###

s9 = pd.read_excel(snakemake.input.supplement, sheet_name="S9", dtype=str)
s8 = pd.read_excel(snakemake.input.supplement, sheet_name="S8", dtype=str)
s9["ID"] = s9["ID"].str.strip()
s8["ID"] = s8["ID"].str.strip()
missing = sorted(set(families) - set(s9.columns))
if missing:
    raise ValueError(f"evaluation: families {missing} are not columns of table S9 ({list(s9.columns[1:])})")

metadata = pd.read_csv(snakemake.input.metadata, sep="\t", dtype=str)
species = dict(zip(metadata["Sample_ID"].str.strip(), metadata["full_species_name"]))

edges = read_edges(snakemake.input.edges)
reports = {os.path.basename(p).replace("_final_amr_report.parquet", ""): pd.read_parquet(p) for p in snakemake.input.reports}
samples = sorted(s for s in reports if s in set(s9["ID"]))
skipped = sorted(set(reports) - set(samples))
print(f"Evaluated samples: {samples}" + (f"; not in the study's tables: {skipped}" if skipped else ""))


###
### Calls per sample and family
###

def norm_variant(name):
    """PCR/MS/CARD variant names into one spelling: AA(6')-lb-cr, AAC(6')-Ib-cr -> AAC(6)-IB-CR."""
    n = str(name).upper().replace("'", "").replace(" ", "")
    n = re.sub(r"^AA\(", "AAC(", n)
    return n.replace("-LB", "-IB")


def variant_match(truth, card_name):
    """CARD MCR-1.1 matches the PCR variant MCR-1, CTX-M-15 does not match CTX-M-151."""
    t, c = norm_variant(truth), norm_variant(card_name)
    return c == t or (c.startswith(t) and not c[len(t)].isalnum())


rows, variant_rows, isoform_rows = [], [], []
for sample in samples:
    report = reports[sample]
    card = report[report["ARO_ID"].notna()]
    members = assign_families(card, groups)[["Protein_ID", "Gene_Name", "Posterior_Probability", "Family_Group"]]
    e = edges[sample]
    proteins_per_peptide = e.groupby("Peptide")["Protein_ID"].agg(frozenset)
    truth_row = s9[s9["ID"] == sample].iloc[0]

    for family in families:
        fam = members[members["Family_Group"] == family]
        ids = set(fam["Protein_ID"])
        family_peptides = [p for p, ps in proteins_per_peptide.items() if ps <= ids] if ids else []
        status = str(truth_row[family])
        rows.append({
            "Sample_ID": sample, "Species": species.get(sample, ""), "Family": family,
            "truth": status in ("True positive", "False negative"),
            "paper": status in ("True positive", "False positive"),
            "family_peptides": len(family_peptides),
            "conventional": len(family_peptides) >= min_peptides,
            "max_posterior": float(fam["Posterior_Probability"].max()) if len(fam) else 0.0,
            "proteins_in_graph": len(ids),
        })

        # isoforms of the family: posterior and number of peptides (for the variant comparison)
        if len(fam):
            n_pep = e[e["Protein_ID"].isin(ids)].groupby("Protein_ID")["Peptide"].nunique()
            fam = fam.assign(peptides=fam["Protein_ID"].map(n_pep).fillna(0).astype(int))

        for _, v in s8[(s8["ID"] == sample) & (s8["PCR AMR gene family"] == family)].iterrows():
            truth_variant = str(v["PCR sequence variant"]).strip()
            if not re.search(r"\d", truth_variant.replace("(6", "")):   # "TEM", "CTX-M": no variant known
                continue
            rec = {"Sample_ID": sample, "Species": species.get(sample, ""), "Family": family,
                   "pcr_variant": truth_variant, "paper_variant": v["MS sequence variant"],
                   "paper_correct": str(v["AMR sequence variant found"]).strip() == "Correct",
                   "paper_tied": len(str(v["MS sequence variant"]).split(";"))}
            if len(fam):
                fam = fam.assign(is_truth=fam["Gene_Name"].map(lambda g: variant_match(truth_variant, g)))
                top_pep = fam[fam["peptides"] == fam["peptides"].max()]
                top_post = fam[fam["Posterior_Probability"] >= fam["Posterior_Probability"].max() - 1e-9]
                true_iso = fam[fam["is_truth"]]
                rec.update({
                    "conventional_variants": ";".join(sorted(top_pep["Gene_Name"]))[:200],
                    "conventional_tied": len(top_pep),
                    "conventional_correct": bool(top_pep["is_truth"].any()),
                    "noisy_or_variants": ";".join(sorted(top_post["Gene_Name"]))[:200],
                    "noisy_or_tied": len(top_post),
                    "noisy_or_correct": bool(top_post["is_truth"].any()),
                    "truth_in_graph": bool(len(true_iso)),
                    "truth_posterior": float(true_iso["Posterior_Probability"].max()) if len(true_iso) else np.nan,
                    "best_other_posterior": float(fam.loc[~fam["is_truth"], "Posterior_Probability"].max())
                                            if (~fam["is_truth"]).any() else np.nan,
                })
                isoform_rows.append(fam.assign(Sample_ID=sample, pcr_variant=truth_variant))
            variant_rows.append(rec)

calls = pd.DataFrame(rows)
calls["noisy_or"] = calls["max_posterior"] >= threshold
calls.to_csv(out.family_calls, sep="\t", index=False)
variants = pd.DataFrame(variant_rows)
variants.to_csv(out.variant_calls, sep="\t", index=False)


###
### Metrics
###

def outcome(truth, call):
    return np.select([truth & call, truth & ~call, ~truth & call], ["TP", "FN", "FP"], "TN")


metrics = []
for m in METHODS:
    o = pd.Series(outcome(calls["truth"], calls[m]))
    tp, fn, fp, tn = (int((o == k).sum()) for k in ["TP", "FN", "FP", "TN"])
    vcol = f"{m}_correct"
    v = variants[vcol].dropna() if vcol in variants else pd.Series(dtype=bool)
    tcol = f"{m}_tied"
    metrics.append({"method": m, "TP": tp, "FN": fn, "FP": fp, "TN": tn,
                    "sensitivity": tp / (tp + fn) if tp + fn else np.nan,
                    "specificity": tn / (tn + fp) if tn + fp else np.nan,
                    "variant_accuracy": v.astype(bool).mean() if len(v) else np.nan,
                    "variants_evaluated": len(v),
                    "median_variants_reported": variants[tcol].median() if tcol in variants and len(v) else np.nan})
metrics = pd.DataFrame(metrics)
metrics.to_csv(out.metrics, sep="\t", index=False)
print(metrics.to_string(index=False))


###
### 1. Family x sample matrix per method (as Figure 4 of the study)
###

COLOURS = {"TP": "#1b9e77", "FN": "#d73027", "FP": "#fc8d59", "TN": "#f2f2f2"}
active = [f for f in families if calls.loc[calls["Family"] == f, ["truth", "paper", "conventional", "noisy_or"]].any().any()]
active = active or families
cols = [f"{s}\n({species.get(s, '')})" for s in samples]
fig, axes = plt.subplots(1, 3, figsize=(max(9, 3 * (1.1 * len(samples) + 1.5)), 0.45 * len(active) + 2.2), sharey=True)
for ax, m in zip(axes, METHODS):
    for i, f in enumerate(active):
        for j, s in enumerate(samples):
            r = calls[(calls["Family"] == f) & (calls["Sample_ID"] == s)].iloc[0]
            o = outcome(np.array([r["truth"]]), np.array([r[m]]))[0]
            ax.add_patch(plt.Rectangle((j, i), 1, 1, facecolor=COLOURS[o], edgecolor="white", linewidth=1.5))
            label = {"paper": o if o != "TN" else "",
                     "conventional": f"{r['family_peptides']}" if r["family_peptides"] or o != "TN" else "",
                     "noisy_or": f"{r['max_posterior']:.2f}" if r["proteins_in_graph"] else ""}[m]
            ax.text(j + 0.5, i + 0.5, label, ha="center", va="center", fontsize=7,
                    color="white" if o in ("TP", "FN") else "black")
    ax.set_xlim(0, len(samples)); ax.set_ylim(len(active), 0)
    ax.set_xticks(np.arange(len(samples)) + 0.5); ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(active)) + 0.5); ax.set_yticklabels(active, fontsize=8)
    ax.set_title(METHOD_LABEL[m] + {"paper": "", "conventional": "\nnumber: family-specific peptides",
                                     "noisy_or": "\nnumber: highest posterior in the family"}[m], fontsize=9)
    ax.tick_params(length=0)
    for side in ax.spines.values():
        side.set_visible(False)
handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c) for c in COLOURS.values()]
fig.legend(handles, ["true positive", "false negative", "false positive", "true negative"], loc="lower center",
           ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.04))
fig.suptitle("AMR gene families per sample against PCR/NGS (families with any positive result)", fontsize=11)
fig.tight_layout(rect=(0, 0.03, 1, 0.96))
fig.savefig(out.family_matrix, dpi=200, bbox_inches="tight")
plt.close(fig)


###
### 2. Performance per method (as Figure 3 of the study)
###

fig, ax = plt.subplots(figsize=(8, 3.8))
measures = [("sensitivity", "Sensitivity"), ("specificity", "Specificity"), ("variant_accuracy", "Variant accuracy")]
width = 0.26
for k, m in enumerate(METHODS):
    r = metrics[metrics["method"] == m].iloc[0]
    vals = [r[c] for c, _ in measures]
    bars = ax.bar(np.arange(3) + (k - 1) * width, np.nan_to_num(vals), width, label=METHOD_LABEL[m],
                  color=["#7570b3", "#1b9e77", "#d95f02"][k])
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.01, "n/a" if np.isnan(v) else f"{v:.0%}",
                ha="center", va="bottom", fontsize=7)
ax.set_xticks(range(3)); ax.set_xticklabels([l for _, l in measures])
ax.set_ylim(0, 1.15); ax.set_ylabel("Share")
counts = "; ".join(f"{METHOD_LABEL[r.method].split(' (')[0]}: TP {r.TP}, FN {r.FN}, FP {r.FP}, TN {r.TN}"
                   for r in metrics.itertuples())
res = "; ".join(f"{METHOD_LABEL[r.method].split(' (')[0]}: {r.median_variants_reported:g}"
                for r in metrics.itertuples() if not np.isnan(r.median_variants_reported))
ax.set_title(f"{len(samples)} samples × {len(families)} families, {int(variants.shape[0])} PCR variants\n{counts}\n"
             f"Variant correct = PCR variant among the reported best variants; median number reported: {res}", fontsize=8)
ax.legend(fontsize=7, loc="upper center", ncol=3, bbox_to_anchor=(0.5, -0.12), frameon=False)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.savefig(out.performance, dpi=200, bbox_inches="tight")
plt.close(fig)


###
### 3. Sensitivity and specificity over the posterior threshold
###

grid = np.linspace(0, 1, 201)
sens = [((calls["max_posterior"] >= t) & calls["truth"]).sum() / max(calls["truth"].sum(), 1) for t in grid]
spec = [((calls["max_posterior"] < t) & ~calls["truth"]).sum() / max((~calls["truth"]).sum(), 1) for t in grid]
fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(grid, sens, color="#d95f02", label="Noisy-OR sensitivity")
ax.plot(grid, spec, color="#d95f02", linestyle="--", label="Noisy-OR specificity")
for m, colour in [("conventional", "#1b9e77"), ("paper", "#7570b3")]:
    r = metrics[metrics["method"] == m].iloc[0]
    ax.axhline(r["sensitivity"], color=colour, linewidth=1, label=f"{METHOD_LABEL[m]} sensitivity")
    ax.axhline(r["specificity"], color=colour, linewidth=1, linestyle="--", label=f"{METHOD_LABEL[m]} specificity")
ax.axvline(threshold, color="grey", linestyle=":", linewidth=1)
ax.set_xlabel("Posterior threshold for calling an AMR gene family"); ax.set_ylabel("Share")
ax.set_ylim(-0.02, 1.05)
ax.legend(fontsize=7, loc="lower left")
ax.set_title("Family-level calls over the posterior threshold (dotted: configured threshold)", fontsize=10)
fig.savefig(out.threshold, dpi=200, bbox_inches="tight")
plt.close(fig)


###
### 4. Posteriors of present and absent families, and of the true variant against its isoforms
###

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5), gridspec_kw={"width_ratios": [1, 1.6]})
rng = np.random.default_rng(1)
in_graph = calls[calls["proteins_in_graph"] > 0]
for x, (present, label) in enumerate([(True, "present (PCR)"), (False, "absent (PCR)")]):
    d = in_graph[in_graph["truth"] == present]
    ax1.scatter(x + rng.uniform(-0.15, 0.15, len(d)), d["max_posterior"], s=22, alpha=0.8,
                color="#1b9e77" if present else "#d73027")
    for _, r in d[d["max_posterior"] >= threshold].iterrows() if not present else []:
        ax1.annotate(f"{r['Family']} {r['Sample_ID']}", (x, r["max_posterior"]), fontsize=6, xytext=(8, 0),
                     textcoords="offset points")
ax1.axhline(threshold, color="grey", linestyle=":", linewidth=1)
ax1.set_xticks([0, 1]); ax1.set_xticklabels(["present (PCR)", "absent (PCR)"])
ax1.set_xlim(-0.6, 1.6); ax1.set_ylim(-0.03, 1.05)
ax1.set_ylabel("Highest posterior in the family")
ax1.set_title("Families with at least one protein in the graph", fontsize=9)

if isoform_rows:
    iso = pd.concat(isoform_rows, ignore_index=True)
    keys = list(iso.groupby(["Sample_ID", "pcr_variant"], sort=False).groups)
    for y, (s, v) in enumerate(keys):
        d = iso[(iso["Sample_ID"] == s) & (iso["pcr_variant"] == v)]
        others = d[~d["is_truth"]]
        ax2.scatter(others["Posterior_Probability"], y + rng.uniform(-0.25, 0.25, len(others)), s=6, color="#999999", alpha=0.5)
        t = d[d["is_truth"]]
        ax2.scatter(t["Posterior_Probability"], [y] * len(t), s=60, color="#d95f02", edgecolor="black", zorder=3)
    ax2.set_yticks(range(len(keys))); ax2.set_yticklabels([f"{v} ({s})" for s, v in keys], fontsize=7)
    ax2.set_xlim(-0.03, 1.03); ax2.invert_yaxis()
    ax2.set_xlabel("Posterior probability")
    ax2.set_title("PCR variant (orange) against the other isoforms of its family (grey)", fontsize=9)
else:
    ax2.axis("off")
fig.tight_layout()
fig.savefig(out.posteriors, dpi=200, bbox_inches="tight")
plt.close(fig)
print("Evaluation written")
