"""
Comparison with the original study (Blumenscheit et al. 2026, Mol Cell Proteomics 25(4) 101539) on the
samples of this run and the 29 AMR gene families of the study.

Truth (PCR/NGS) and the study's own MS result per sample and family come from supplementary table S9
(True/False positive/negative), the sequence variants from table S8. Three calls per sample and family:
  paper         the study's MS result (rawDIAtect: >= 3 family-specific peptides, reduced CARD database)
  conventional  the same rule on this pipeline's DIA-NN search: peptides whose proteins all belong to the
                family, at least min_family_peptides of them
  noisy_or      the highest posterior of any protein of the family >= posterior_threshold
  family_call   the family-level call of amr_families.py: posterior over all groups of the family (+ proteome
                copies of the gene) >= posterior_threshold and >= min_coherent_peptides confident peptides on
                one protein; its variant = the single variant that explains the most confident family
                peptides ("unresolved" and "no family call" count as not correct)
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

from amr_families import family_calls
from amr_plotting import assign_families, parse_families, read_edges
from plot_layout import turn_vertical

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

threshold = float(snakemake.params.threshold)
min_peptides = int(snakemake.params.min_family_peptides)
vertical_from = int(snakemake.params.vertical_from_samples)
groups = parse_families([{k: v} for k, v in snakemake.params.families.items()])
families = [label for label, _ in groups]
fam_settings = snakemake.params.family_settings
METHODS = ["paper", "conventional", "noisy_or", "family_call"]
METHOD_LABEL = {"paper": "Paper (rawDIAtect)", "conventional": f"Conventional (≥{min_peptides} family peptides)",
                "noisy_or": f"Noisy-OR (P ≥ {threshold})",
                "family_call": f"Noisy-OR family (P ≥ {threshold}, ≥{fam_settings['min_coherent_peptides']} on one protein)"}
METHOD_COLOUR = {"paper": "#7570b3", "conventional": "#1b9e77", "noisy_or": "#d95f02", "family_call": "#e7298a"}
out = snakemake.output
os.makedirs(os.path.dirname(out.family_calls), exist_ok=True)


###
### Truth and the study's results
###

s9 = pd.read_excel(snakemake.input.supplement, sheet_name="S9", dtype=str)
s8 = pd.read_excel(snakemake.input.supplement, sheet_name="S8", dtype=str)
# The supplement writes three isolates with hyphens where the raw files (PXD056051) use underscores;
# map them to the pipeline's sample names (the supplement itself stays unchanged)
SUPPLEMENT_ID_MAP = {"667-17": "667_17", "457-19-1": "457_19_1", "547-13": "547_13"}
s9["ID"] = s9["ID"].str.strip().replace(SUPPLEMENT_ID_MAP)
s8["ID"] = s8["ID"].str.strip().replace(SUPPLEMENT_ID_MAP)
missing = sorted(set(families) - set(s9.columns))
if missing:
    raise ValueError(f"evaluation: families {missing} are not columns of table S9 ({list(s9.columns[1:])})")

# species of the sample: metadata, else the Aim 1 result (sample_species.py)
sample_species = pd.read_csv(snakemake.input.species, sep="\t", dtype=str).fillna("")
species = dict(zip(sample_species["Sample_ID"], sample_species["full_species_name"]))

edges = read_edges(snakemake.input.edges)
reports = {os.path.basename(p).replace("_final_amr_report.parquet", ""): pd.read_parquet(p) for p in snakemake.input.reports}
for r in reports.values():                    # noisy_or: legacy has no groups: every protein is its own group
    if "Group_ID" not in r.columns:
        r["Group_ID"] = r["Protein_ID"]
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
    # family-level calls (amr_families.py) on the study's families instead of CARD's
    fc = family_calls(e, report.assign(Group_ID=report["Group_ID"].fillna(report["Protein_ID"])),
                      members.rename(columns={"Family_Group": "Family"})[["Protein_ID", "Family"]],
                      dict(zip(card["Protein_ID"], card["Gene_Name"].fillna(card["Protein_ID"]))),
                      set(card["Protein_ID"]), crap_prefix=snakemake.params.crap_prefix, threshold=threshold,
                      **{k: fam_settings[k] for k in ["confident_pep", "min_coherent_peptides",
                                                      "homolog_min_peptides", "homolog_min_shared"]},
                      catch_all=fam_settings.get("catch_all_families", ["without subfamily"])).set_index("Family")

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
            "family_posterior": float(fc.at[family, "Family_Posterior"]) if family in fc.index else 0.0,
            "coherent_peptides": int(fc.at[family, "Coherent_Peptides"]) if family in fc.index else 0,
            "family_call": bool(fc.at[family, "Family_Call"]) if family in fc.index else False,
            "variant_status": fc.at[family, "Variant_Status"] if family in fc.index else "not in graph",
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
                    # the same tie in groups of indistinguishable proteins (a group counts once)
                    "noisy_or_tied_groups": top_post["Protein_ID"].map(dict(zip(report["Protein_ID"], report["Group_ID"]))).nunique(),
                    "truth_in_graph": bool(len(true_iso)),
                    "truth_posterior": float(true_iso["Posterior_Probability"].max()) if len(true_iso) else np.nan,
                    "best_other_posterior": float(fam.loc[~fam["is_truth"], "Posterior_Probability"].max())
                                            if (~fam["is_truth"]).any() else np.nan,
                })
                isoform_rows.append(fam.assign(Sample_ID=sample, pcr_variant=truth_variant))
            if family in fc.index:
                # only called families report a variant; "unresolved" and "no family call" count as not correct
                called = bool(fc.at[family, "Family_Call"])
                reported = [g for grp in str(fc.at[family, "Variant_Members"]).split("; ") for g in grp.split(",") if g] if called else []
                rec.update({"family_call_variants": (fc.at[family, "Variant_Call"] or "unresolved") if called else "no family call",
                            "family_call_tied": len(reported) if reported else np.nan,
                            "family_call_correct": any(variant_match(truth_variant, g) for g in reported)})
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

# 95% bootstrap intervals, resampling whole samples (isolates) with replacement
B = 2000
rng_boot = np.random.default_rng(42)
by_sample = {s: calls[calls["Sample_ID"] == s] for s in samples}
v_by_sample = {s: variants[variants["Sample_ID"] == s] for s in samples} if len(variants) else {}
boot = {m: {"sensitivity": [], "specificity": [], "variant_accuracy": []} for m in METHODS}
for _ in range(B):
    pick = rng_boot.choice(samples, size=len(samples), replace=True)
    c = pd.concat([by_sample[s] for s in pick])
    v = pd.concat([v_by_sample[s] for s in pick]) if v_by_sample else pd.DataFrame()
    for m in METHODS:
        t, k = c["truth"].to_numpy(bool), c[m].to_numpy(bool)
        boot[m]["sensitivity"].append((t & k).sum() / t.sum() if t.sum() else np.nan)
        boot[m]["specificity"].append((~t & ~k).sum() / (~t).sum() if (~t).sum() else np.nan)
        col = f"{m}_correct"
        vv = v[col].dropna() if col in v else pd.Series(dtype=bool)
        boot[m]["variant_accuracy"].append(vv.astype(bool).mean() if len(vv) else np.nan)
for measure in ["sensitivity", "specificity", "variant_accuracy"]:
    metrics[f"{measure}_ci_low"] = [np.nanpercentile(boot[m][measure], 2.5) if not np.all(np.isnan(boot[m][measure])) else np.nan for m in METHODS]
    metrics[f"{measure}_ci_high"] = [np.nanpercentile(boot[m][measure], 97.5) if not np.all(np.isnan(boot[m][measure])) else np.nan for m in METHODS]
metrics.to_csv(out.metrics, sep="\t", index=False)
print(metrics.to_string(index=False))


###
### 1. Family x sample matrix per method (as Figure 4 of the study)
###

COLOURS = {"TP": "#1b9e77", "FN": "#d73027", "FP": "#fc8d59", "TN": "#f2f2f2"}
active = [f for f in families if calls.loc[calls["Family"] == f, ["truth", *METHODS]].any().any()]
active = active or families
# samples on the x-axis, or on the y-axis when the three panels would get too wide (many samples)
width, height = max(9, len(METHODS) * (1.1 * len(samples) + 1.5)), 0.45 * len(active) + 2.2
vertical = turn_vertical(len(samples), width, height, vertical_from)
if vertical:
    cols = [f"{s} ({species.get(s, '')})" for s in samples]
    width = max(9, len(METHODS) * (0.6 * len(active) + 1) + 0.08 * max(len(c) for c in cols))   # sample labels once (sharey)
    height = 0.35 * len(samples) + 0.06 * max(len(f) for f in active) + 2.2
else:
    cols = [f"{s}\n({species.get(s, '')})" for s in samples]
fig, axes = plt.subplots(1, len(METHODS), figsize=(width, height), sharey=True)
for ax, m in zip(axes, METHODS):
    for i, f in enumerate(active):
        for j, s in enumerate(samples):
            r = calls[(calls["Family"] == f) & (calls["Sample_ID"] == s)].iloc[0]
            o = outcome(np.array([r["truth"]]), np.array([r[m]]))[0]
            x, y = (i, j) if vertical else (j, i)
            ax.add_patch(plt.Rectangle((x, y), 1, 1, facecolor=COLOURS[o], edgecolor="white", linewidth=1.5))
            label = {"paper": o if o != "TN" else "",
                     "conventional": f"{r['family_peptides']}" if r["family_peptides"] or o != "TN" else "",
                     "noisy_or": f"{r['max_posterior']:.2f}" if r["proteins_in_graph"] else "",
                     "family_call": f"{r['family_posterior']:.2f}\n{r['coherent_peptides']}" if r["proteins_in_graph"] else ""}[m]
            ax.text(x + 0.5, y + 0.5, label, ha="center", va="center", fontsize=7,
                    color="white" if o in ("TP", "FN") else "black")
    x_labels, y_labels = (active, cols) if vertical else (cols, active)
    ax.set_xlim(0, len(x_labels)); ax.set_ylim(len(y_labels), 0)
    ax.set_xticks(np.arange(len(x_labels)) + 0.5)
    ax.set_xticklabels(x_labels, rotation=45, ha="right", rotation_mode="anchor", fontsize=8)
    ax.set_yticks(np.arange(len(y_labels)) + 0.5); ax.set_yticklabels(y_labels, fontsize=8)
    ax.set_title(METHOD_LABEL[m] + {"paper": "", "conventional": "\nnumber: family-specific peptides",
                                     "noisy_or": "\nnumber: highest posterior in the family",
                                     "family_call": "\nnumbers: family posterior, confident peptides on one protein"}[m], fontsize=9)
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

fig, ax = plt.subplots(figsize=(9, 3.8))
measures = [("sensitivity", "Sensitivity"), ("specificity", "Specificity"), ("variant_accuracy", "Variant accuracy")]
width = 0.8 / len(METHODS)
for k, m in enumerate(METHODS):
    r = metrics[metrics["method"] == m].iloc[0]
    vals = [r[c] for c, _ in measures]
    lo = np.array([r[f"{c}_ci_low"] for c, _ in measures], dtype=float)
    hi = np.array([r[f"{c}_ci_high"] for c, _ in measures], dtype=float)
    v = np.nan_to_num(np.array(vals, dtype=float))
    err = np.vstack([np.clip(v - np.nan_to_num(lo, nan=v), 0, None), np.clip(np.nan_to_num(hi, nan=v) - v, 0, None)])
    bars = ax.bar(np.arange(3) + (k - (len(METHODS) - 1) / 2) * width, v, width, label=METHOD_LABEL[m],
                  color=METHOD_COLOUR[m], yerr=err, capsize=2, error_kw={"linewidth": 0.8})
    for b, val, h in zip(bars, vals, np.nan_to_num(hi, nan=0)):
        ax.text(b.get_x() + b.get_width() / 2, max(b.get_height(), h) + 0.01, "n/a" if np.isnan(val) else f"{val:.0%}",
                ha="center", va="bottom", fontsize=7)
ax.set_xticks(range(3)); ax.set_xticklabels([l for _, l in measures])
ax.set_ylim(0, 1.2); ax.set_ylabel("Share")
counts = "; ".join(f"{METHOD_LABEL[r.method].split(' (')[0]}: TP {r.TP}, FN {r.FN}, FP {r.FP}, TN {r.TN}"
                   for r in metrics.itertuples())
res = "; ".join(f"{METHOD_LABEL[r.method].split(' (')[0]}: {r.median_variants_reported:g}"
                for r in metrics.itertuples() if not np.isnan(r.median_variants_reported))
ax.set_title(f"{len(samples)} samples × {len(families)} families, {int(variants.shape[0])} PCR variants\n{counts}\n"
             f"Variant correct = PCR variant among the reported best variants; median number reported: {res}\n"
             "Error bars: 95% bootstrap interval, resampling samples", fontsize=8)
ax.legend(fontsize=7, loc="upper center", ncol=2, bbox_to_anchor=(0.5, -0.12), frameon=False)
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
# family call: family posterior over the threshold, coherence rule fixed
coh = calls["coherent_peptides"] >= int(fam_settings["min_coherent_peptides"])
fsens = [((calls["family_posterior"] >= t) & coh & calls["truth"]).sum() / max(calls["truth"].sum(), 1) for t in grid]
fspec = [(~((calls["family_posterior"] >= t) & coh) & ~calls["truth"]).sum() / max((~calls["truth"]).sum(), 1) for t in grid]
ax.plot(grid, fsens, color=METHOD_COLOUR["family_call"], label="Noisy-OR family sensitivity")
ax.plot(grid, fspec, color=METHOD_COLOUR["family_call"], linestyle="--", label="Noisy-OR family specificity")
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
    fps = d[d["max_posterior"] >= threshold].sort_values("max_posterior", ascending=False) if not present else d.iloc[0:0]
    for k, (_, r) in enumerate(fps.iterrows()):
        # labels stacked downwards, so false positives at the same posterior stay readable
        ax1.annotate(f"{r['Family']} {r['Sample_ID']}", (x, r["max_posterior"]), fontsize=6,
                     xytext=(12, -9 * k), textcoords="offset points",
                     arrowprops={"arrowstyle": "-", "color": "#999999", "linewidth": 0.5})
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


###
### 5. Variant accuracy against resolution: how many variants each method reports
###

def placeholder(path, message):
    fig, ax = plt.subplots(figsize=(6, 2))
    ax.text(0.5, 0.5, message, ha="center", va="center")
    ax.axis("off")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


if variants.empty:
    placeholder(out.variant_resolution, "No PCR sequence variant in the evaluated samples.")
else:
    fig, ax = plt.subplots(figsize=(8, 0.35 * len(variants) + 1.8))
    colours = METHOD_COLOUR
    offsets = {m: (k - (len(METHODS) - 1) / 2) * 0.2 for k, m in enumerate(METHODS)}
    for m in METHODS:
        tied, correct = f"{m}_tied", f"{m}_correct"
        if tied not in variants:
            continue
        x = pd.to_numeric(variants[tied], errors="coerce")
        ok = variants[correct].astype("boolean")
        y = np.arange(len(variants)) + offsets[m]
        for filled in (True, False):
            sel = (ok == filled).fillna(False).to_numpy() & x.notna().to_numpy()
            ax.scatter(x[sel], y[sel], s=40, marker="o", edgecolor=colours[m], linewidth=1.3,
                       facecolor=colours[m] if filled else "white",
                       label=f"{METHOD_LABEL[m]}: {'correct' if filled else 'wrong'}")
    ax.set_xscale("log")
    ax.set_yticks(range(len(variants)))
    ax.set_yticklabels([f"{r.pcr_variant} ({r.Sample_ID})" for r in variants.itertuples()], fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("Number of variants reported as best (log; 1 = resolved)")
    med = "; ".join(f"{METHOD_LABEL[r.method].split(' (')[0]}: accuracy {r.variant_accuracy:.0%}, median {r.median_variants_reported:g} reported"
                    for r in metrics.itertuples() if not np.isnan(r.median_variants_reported))
    ax.set_title(f"Variant calls: correct (filled) or wrong (open) against how many variants were reported\n{med}", fontsize=8)
    ax.legend(fontsize=6, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False)
    fig.savefig(out.variant_resolution, dpi=200, bbox_inches="tight")
    plt.close(fig)


###
### 6. UpSet: which sample-family pairs truth and each method call positive
###

sets = {"PCR/NGS": calls["truth"], **{METHOD_LABEL[m].split(" (")[0]: calls[m] for m in METHODS}}
names = list(sets)
membership = pd.DataFrame(sets).astype(bool)
membership = membership[membership.any(axis=1)]
if membership.empty:
    placeholder(out.upset, "No positive call in any method.")
else:
    combos = membership.value_counts().sort_values(ascending=False)
    fig, (ax_bar, ax_dots) = plt.subplots(2, 1, figsize=(max(5, 0.7 * len(combos) + 2.5), 4.2),
                                          gridspec_kw={"height_ratios": [2, 1.1]}, sharex=True)
    x = np.arange(len(combos))
    colour = ["#1b9e77" if c[0] else "#d73027" for c in combos.index]   # with or without PCR support
    ax_bar.bar(x, combos.to_numpy(), color=colour)
    for xi, v in zip(x, combos.to_numpy()):
        ax_bar.text(xi, v, str(v), ha="center", va="bottom", fontsize=7)
    ax_bar.set_ylabel("Sample-family pairs")
    ax_bar.set_title("Positive calls shared between PCR/NGS and the methods\n(green: confirmed by PCR/NGS, red: "
                     "not; a column without PCR/NGS is a false positive, PCR/NGS alone a family no method found)", fontsize=8)
    for side in ("top", "right"):
        ax_bar.spines[side].set_visible(False)
    for j, combo in enumerate(combos.index):
        on = [i for i, flag in enumerate(combo) if flag]
        ax_dots.scatter([j] * len(names), range(len(names)), color="#dddddd", s=40)
        ax_dots.scatter([j] * len(on), on, color="black", s=40)
        if len(on) > 1:
            ax_dots.plot([j, j], [min(on), max(on)], color="black", linewidth=1.5)
    ax_dots.set_yticks(range(len(names))); ax_dots.set_yticklabels(names, fontsize=8)
    ax_dots.invert_yaxis()
    ax_dots.set_xticks([])
    for side in ax_dots.spines.values():
        side.set_visible(False)
    fig.tight_layout()
    fig.savefig(out.upset, dpi=200, bbox_inches="tight")
    plt.close(fig)


###
### 7. Does the posterior add anything to counting family peptides?
###

fig, ax = plt.subplots(figsize=(6.5, 4.5))
rng7 = np.random.default_rng(7)
d = calls[calls["proteins_in_graph"] > 0]
for present, colour, label in [(True, "#1b9e77", "present (PCR/NGS)"), (False, "#d73027", "absent (PCR/NGS)")]:
    e = d[d["truth"] == present]
    ax.scatter(e["family_peptides"] + rng7.uniform(-0.2, 0.2, len(e)), e["max_posterior"] + rng7.uniform(-0.01, 0.01, len(e)),
               s=24, alpha=0.75, color=colour, label=label)
ax.axhline(threshold, color="grey", linestyle=":", linewidth=1)
ax.axvline(min_peptides - 0.5, color="grey", linestyle="--", linewidth=1)
ax.set_xscale("symlog", linthresh=1)
ax.set_xlabel("Family-specific peptides (conventional evidence, symlog)")
ax.set_ylabel("Highest posterior in the family")
ax.set_title(f"Family calls: posterior against family-specific peptides\n(dotted: posterior threshold {threshold}, "
             f"dashed: ≥ {min_peptides} peptides; upper left = found only by Noisy-OR)", fontsize=9)
ax.legend(fontsize=7, loc="lower right")
fig.savefig(out.posterior_vs_peptides, dpi=200, bbox_inches="tight")
plt.close(fig)
print("Evaluation written")
