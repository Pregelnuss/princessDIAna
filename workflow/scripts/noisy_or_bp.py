"""
Noisy-OR protein inference by loopy belief propagation (sum-product), vectorised over all edges.
Used by run_noisy_or_bp.py (the inference rule) and foi_sensitivity.py (posteriors over a parameter grid).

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
being split over the members.
"""
import numpy as np
import pandas as pd


def sigmoid(x):
    return 1 / (1 + np.exp(-x))


def noisy_or_bp(edges, prior, leak, inhibition, damping, tolerance, max_iterations, group_indistinguishable=True,
                log=print):
    """
    edges: Peptide, Protein_ID, PEP. Returns (result, history): result has one row per protein with
    Protein_ID, Group_ID, Posterior_Probability, Num_Peptides, Group_Size; history one row per iteration.
    """
    # one edge per peptide-protein pair, the best (lowest) PEP of the peptide
    edges = edges.groupby(["Peptide", "Protein_ID"], as_index=False)["PEP"].min()

    # proteins with identical peptide sets -> one node, named after its first member
    peptide_sets = edges.groupby("Protein_ID")["Peptide"].agg(lambda x: ";".join(sorted(x))) #changed because some probabilities were falsly at 1 (otherwise the key is only the alphabetically first peptide fuck"
    if group_indistinguishable:
        group_of = peptide_sets.reset_index().groupby("Peptide")["Protein_ID"].transform("min")
        group_of.index = peptide_sets.index
    else:
        group_of = pd.Series(peptide_sets.index, index=peptide_sets.index)
    members = group_of.value_counts()
    log(f"{len(group_of)} proteins in {len(members)} groups of indistinguishable proteins "
        f"(largest: {members.iloc[0]} proteins)")
    edges = (edges.assign(Protein_ID=edges["Protein_ID"].map(group_of))
                  .groupby(["Peptide", "Protein_ID"], as_index=False)["PEP"].min())
    pep_idx, peptides = pd.factorize(edges["Peptide"])
    prot_idx, proteins = pd.factorize(edges["Protein_ID"])
    n_pep, n_prot = len(peptides), len(proteins)
    log(f"{len(edges)} edges, {n_pep} peptides, {n_prot} proteins")

    pep_value = np.clip(edges.groupby("Peptide")["PEP"].min().reindex(peptides).to_numpy(), 1e-6, 1 - 1e-6)
    lam0, lam1 = pep_value, 1 - pep_value               # evidence for Y = 0 / Y = 1, per peptide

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
            log(f"Iter {iteration}: max_change={change:.6f}")
        if change < tolerance:
            log(f"Converged at iteration {iteration}")
            break
    else:
        log(f"WARNING: not converged after {max_iterations} iterations (max_change={change:.6f})")

    groups = pd.DataFrame({
        "Group_ID": proteins,
        "Posterior_Probability": belief,
        "Num_Peptides": np.bincount(prot_idx, minlength=n_prot),
    })
    result = (pd.DataFrame({"Protein_ID": group_of.index, "Group_ID": group_of.to_numpy()})
                .merge(groups, on="Group_ID")
                .assign(Group_Size=lambda d: d["Group_ID"].map(members))
                .sort_values("Posterior_Probability", ascending=False))
    return result, pd.DataFrame(history)
