"""
Performance against PCR/NGS over the grid of Noisy-OR prior x leak probability (amr_visualization:
sensitivity), for the two Noisy-OR methods of evaluate_vs_paper.py:
  noisy_or     highest posterior of any protein (group) of the family >= posterior_threshold
  family_call  family-level call of amr_families.py (family posterior >= threshold and coherence)
For every grid cell the inference (loopy BP, noisy_or_bp.py) is run again on every sample's graph with all
other parameters as configured; truth and test cases are those of evaluate_vs_paper.py (table S9, the 29
families of evaluation: families). The configured cell must reproduce evaluate_vs_paper.py's metrics.tsv.

Outputs:
  metrics  one row per prior, leak and method: TP, FP, FN, TN, sensitivity, specificity
  calls    one row per prior, leak, sample and family: truth, max_posterior, noisy_or, family_posterior,
           coherent_peptides, family_call
"""
import os
import sys

import pandas as pd

from amr_families import family_calls
from amr_plotting import assign_families, parse_families
from noisy_or_bp import noisy_or_bp

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

p = snakemake.params
inf = p.inference
fam_settings = p.family_settings
threshold = float(p.threshold)
priors, leaks = [float(x) for x in p.priors], [float(x) for x in p.leaks]
groups = parse_families([{k: v} for k, v in p.families.items()])
families = [label for label, _ in groups]

# truth: table S9 (same sample-name mapping as evaluate_vs_paper.py)
s9 = pd.read_excel(snakemake.input.supplement, sheet_name="S9", dtype=str)
s9["ID"] = s9["ID"].str.strip().replace({"667-17": "667_17", "457-19-1": "457_19_1", "547-13": "547_13"})
truth_of = s9.set_index("ID")

rows = []
for edges_path, report_path in zip(snakemake.input.edges, snakemake.input.reports):
    sample = os.path.basename(edges_path).replace("_edges.parquet", "")
    if sample not in truth_of.index:
        continue
    edges = pd.read_parquet(edges_path)
    report = pd.read_parquet(report_path, columns=["Protein_ID", "Gene_Name", "AMR_Family", "ARO_ID"])
    card = report[report["ARO_ID"].notna()]
    members = assign_families(card, groups)[["Protein_ID", "Gene_Name", "AMR_Family", "Family_Group"]]
    names = dict(zip(card["Protein_ID"], card["Gene_Name"].fillna(card["Protein_ID"])))
    family_of = members.rename(columns={"Family_Group": "Family"})[["Protein_ID", "Family"]]
    for prior in priors:
        for leak in leaks:
            result, history = noisy_or_bp(edges, prior, leak, float(inf["inhibition_probability"]),
                                          float(inf["damping"]), float(inf["tolerance"]),
                                          int(inf["max_iterations"]), bool(inf["group_indistinguishable"]),
                                          log=lambda *a: None)
            post = result[["Protein_ID", "Group_ID", "Posterior_Probability"]]
            best = (members.merge(post, on="Protein_ID").groupby("Family_Group")["Posterior_Probability"].max())
            fc = family_calls(edges, post, family_of, names, set(card["Protein_ID"]),
                              crap_prefix=p.crap_prefix, threshold=threshold,
                              **{k: fam_settings[k] for k in ["confident_pep", "min_coherent_peptides",
                                                              "homolog_min_peptides", "homolog_min_shared"]},
                              catch_all=fam_settings.get("catch_all_families", ["without subfamily"])
                              ).set_index("Family")
            for family in families:
                status = str(truth_of.at[sample, family])
                max_post = float(best.get(family, 0.0))
                rows.append({
                    "prior": prior, "leak": leak, "Sample_ID": sample, "Family": family,
                    "truth": status in ("True positive", "False negative"),
                    "max_posterior": max_post,
                    "noisy_or": max_post >= threshold,
                    "family_posterior": float(fc.at[family, "Family_Posterior"]) if family in fc.index else 0.0,
                    "coherent_peptides": int(fc.at[family, "Coherent_Peptides"]) if family in fc.index else 0,
                    "family_call": bool(fc.at[family, "Family_Call"]) if family in fc.index else False,
                    "iterations": len(history),
                })
            print(f"{sample} prior={prior:g} leak={leak:g}: {len(history)} iterations", flush=True)

calls = pd.DataFrame(rows)
calls.to_csv(snakemake.output.calls, sep="\t", index=False)

metrics = []
for (prior, leak), cell in calls.groupby(["prior", "leak"]):
    for method in ["noisy_or", "family_call"]:
        t, c = cell["truth"], cell[method]
        tp, fp = int((t & c).sum()), int((~t & c).sum())
        fn, tn = int((t & ~c).sum()), int((~t & ~c).sum())
        metrics.append({"prior": prior, "leak": leak, "method": method, "TP": tp, "FP": fp, "FN": fn, "TN": tn,
                        "sensitivity": tp / (tp + fn) if tp + fn else float("nan"),
                        "specificity": tn / (tn + fp) if tn + fp else float("nan"),
                        "configured": prior == float(inf["prior"]) and leak == float(inf["leak_probability"])})
metrics = pd.DataFrame(metrics)
metrics.to_csv(snakemake.output.metrics, sep="\t", index=False)
print(metrics.to_string(index=False))
