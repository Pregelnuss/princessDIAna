"""
Noisy-OR protein inference by loopy belief propagation (sum-product), vectorised over all edges.

Model: every protein j is present (X_j = 1) with the prior probability. A peptide i is produced by its
present proteins through a noisy-OR:
    P(Y_i = 0 | X) = (1 - leak) * prod_j inhibition ** X_j
DIA-NN's PEP enters as soft evidence on Y_i: likelihood (PEP, 1 - PEP) for (Y_i = 0, Y_i = 1).

Messages are kept in log-odds per edge. The factor -> protein message of a noisy-OR has a closed form:
with A = (1 - leak) * prod_{k != j} (1 - (1 - inhibition) * mu_k), mu_k = P(X_k = 1) sent by protein k,
    m(X_j = 0) = PEP * A               + (1 - PEP) * (1 - A)
    m(X_j = 1) = PEP * A * inhibition  + (1 - PEP) * (1 - A * inhibition)
A protein sends each peptide its belief without that peptide's own message (cavity), and the factor
messages are damped, which keeps loopy BP from oscillating on the dense isoform clusters.

With group_indistinguishable, proteins with exactly the same peptides are merged into one node first
(as in Fido/PepGM): their posterior is the probability that at least one of them is present, instead of
being split over the members. The output lists every protein with its group's posterior, Group_ID
(first member) and Group_Size.

Same inputs and outputs as run_noisy_or_inference.py (plus Group_ID, Group_Size).
"""
import sys

import numpy as np
import pandas as pd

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

# one edge per peptide-protein pair, the best (lowest) PEP of the peptide
edges = edges.groupby(["Peptide", "Protein_ID"], as_index=False)["PEP"].min()

# proteins with identical peptide sets -> one node, named after its first member
peptide_sets = edges.groupby("Protein_ID")["Peptide"].agg(lambda x: "\x00".join(sorted(x)))
if p.group_indistinguishable:
    group_of = peptide_sets.reset_index().groupby("Peptide")["Protein_ID"].transform("min")
    group_of.index = peptide_sets.index
else:
    group_of = pd.Series(peptide_sets.index, index=peptide_sets.index)
members = group_of.value_counts()
print(f"{len(group_of)} proteins in {len(members)} groups of indistinguishable proteins "
      f"(largest: {members.iloc[0]} proteins)")
edges = (edges.assign(Protein_ID=edges["Protein_ID"].map(group_of))
              .groupby(["Peptide", "Protein_ID"], as_index=False)["PEP"].min())
pep_idx, peptides = pd.factorize(edges["Peptide"])
prot_idx, proteins = pd.factorize(edges["Protein_ID"])
n_pep, n_prot = len(peptides), len(proteins)
print(f"{len(edges)} edges, {n_pep} peptides, {n_prot} proteins")

pep_value = np.clip(edges.groupby("Peptide")["PEP"].min().reindex(peptides).to_numpy(), 1e-6, 1 - 1e-6)
lam0, lam1 = pep_value, 1 - pep_value               # evidence for Y = 0 / Y = 1, per peptide


def sigmoid(x):
    return 1 / (1 + np.exp(-x))


prior_logodds = np.log(prior / (1 - prior))
to_factor = np.full(len(edges), prior_logodds)      # protein -> peptide messages (cavity log-odds)
to_protein = np.zeros(len(edges))                   # peptide -> protein messages (log-odds)
belief = np.full(n_prot, prior)
history = []

for iteration in range(1, max_iterations + 1):
    # peptide (noisy-OR factor) -> protein
    mu = sigmoid(to_factor)
    term = np.log1p(-(1 - inhibition) * mu)                         # log(1 - (1 - q) mu_k) per edge
    total = np.bincount(pep_idx, weights=term, minlength=n_pep)
    A = (1 - leak) * np.exp(total[pep_idx] - term)                  # all other parents of the peptide
    l0, l1 = lam0[pep_idx], lam1[pep_idx]
    m0 = l0 * A + l1 * (1 - A)
    m1 = l0 * A * inhibition + l1 * (1 - A * inhibition)
    new = np.log(m1) - np.log(m0)
    to_protein = damping * to_protein + (1 - damping) * new

    # protein -> peptide: belief without the receiving peptide's own message
    logodds = prior_logodds + np.bincount(prot_idx, weights=to_protein, minlength=n_prot)
    to_factor = logodds[prot_idx] - to_protein

    new_belief = sigmoid(logodds)
    change = float(np.max(np.abs(new_belief - belief)))
    belief = new_belief
    history.append({"iteration": iteration, "max_change": change, "mean_protein_belief": float(belief.mean())})
    if iteration == 1 or iteration % 10 == 0:
        print(f"Iter {iteration}: max_change={change:.6f}")
    if change < tolerance:
        print(f"Converged at iteration {iteration}")
        break
else:
    print(f"WARNING: not converged after {max_iterations} iterations (max_change={change:.6f})")

groups = pd.DataFrame({
    "Group_ID": proteins,
    "Posterior_Probability": belief,
    "Num_Peptides": np.bincount(prot_idx, minlength=n_prot),
})
result = (pd.DataFrame({"Protein_ID": group_of.index, "Group_ID": group_of.to_numpy()})
            .merge(groups, on="Group_ID")
            .assign(Group_Size=lambda d: d["Group_ID"].map(members), Sample_ID=snakemake.wildcards.sample)
            .sort_values("Posterior_Probability", ascending=False))
result.to_parquet(snakemake.output.posteriors, index=False)
pd.DataFrame(history).to_csv(snakemake.output.convergence, sep="\t", index=False)

post = result["Posterior_Probability"]
print(f"Groups with P > 0.5: {(belief > 0.5).sum()}, P > 0.9: {(belief > 0.9).sum()}; proteins with P > 0.5: "
      f"{(post > 0.5).sum()}, P > 0.9: {(post > 0.9).sum()}, mean {post.mean():.4f}, median {post.median():.4f}")
