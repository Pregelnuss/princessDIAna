"""
Noisy-OR protein inference by loopy belief propagation, see noisy_or_bp.py for the model.

With group_indistinguishable, proteins with exactly the same peptides are one node; the output lists every
protein with its group's posterior, Group_ID (first member) and Group_Size.

Same inputs and outputs as run_noisy_or_inference.py (plus Group_ID, Group_Size).
"""
import sys

import numpy as np
import pandas as pd

from noisy_or_bp import noisy_or_bp

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

p = snakemake.params
prior, leak, inhibition = float(p.prior), float(p.leak_probability), float(p.inhibition_probability)
damping, tolerance, max_iterations = float(p.damping), float(p.tolerance), int(p.max_iterations)
print(f"Sample {snakemake.wildcards.sample}: prior={prior}, leak={leak}, inhibition={inhibition}, "
      f"damping={damping}, tolerance={tolerance}, max_iterations={max_iterations}")

edges = pd.read_parquet(snakemake.input.edges)
if edges.empty:
    pd.DataFrame(columns=["Protein_ID", "Posterior_Probability", "Num_Peptides", "Sample_ID"]).to_parquet(snakemake.output.posteriors, index=False)
    pd.DataFrame(columns=["iteration", "max_change", "mean_protein_belief"]).to_csv(snakemake.output.convergence, sep="\t", index=False)
    sys.exit(0)

result, history = noisy_or_bp(edges, prior, leak, inhibition, damping, tolerance, max_iterations,
                              group_indistinguishable=p.group_indistinguishable)
result["Sample_ID"] = snakemake.wildcards.sample
result.to_parquet(snakemake.output.posteriors, index=False)
history.to_csv(snakemake.output.convergence, sep="\t", index=False)

post = result["Posterior_Probability"]
belief = result.drop_duplicates("Group_ID")["Posterior_Probability"]
print(f"Groups with P > 0.5: {(belief > 0.5).sum()}, P > 0.9: {(belief > 0.9).sum()}; proteins with P > 0.5: "
      f"{(post > 0.5).sum()}, P > 0.9: {(post > 0.9).sum()}, mean {post.mean():.4f}, median {post.median():.4f}")
