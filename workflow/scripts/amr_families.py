"""
Family-level AMR calls and, separately, variant calls (used by call_families.py and evaluate_vs_paper.py).

Why an extra step: the Noisy-OR posterior belongs to one protein (or one group of proteins with identical
peptides). Near-identical isoforms of a family (CTX-M, TEM, OXA, ...) each explain part of the same
peptides, so the evidence for the family is split between them and the best isoform can stay low although
the family is clearly present (e.g. CTX-M with 23 confident peptides, best isoform 0.27). The same happens
when the reference proteome contains a copy of the gene itself (mecA in the MRSA proteome of USA300):
the CARD protein and the proteome copy split the posterior ~50/50.

Family call (per sample and family):
  family proteins    the CARD proteins of the family plus proteome proteins that are copies/homologs of it:
                     >= homolog_min_peptides observed peptides of which >= homolog_min_shared also belong
                     to the family's CARD proteins (peptide evidence instead of a sequence search).
  family posterior   1 - prod(1 - P_g) over the distinct groups g of the family's proteins: the
                     probability that at least one of them is present if the groups were independent.
                     Isoforms competing for the same peptides are negatively dependent, for which this is a
                     lower bound (conservative); the posteriors are loopy-BP approximations.
  coherence          the most confident peptides (PEP <= confident_pep) on a single family protein. A real
                     gene gives several peptides of one protein; scattered single peptides that each hit a
                     different isoform of a large family (5 weak OXA peptides in S. aureus) do not.
                     A peptide that proteins of several families share counts only for the family with the
                     highest coherence before this rule (ties: for each of them): CARD's family boundaries cut
                     through some sequence clusters (OXA-1 shares 12 peptides with members of "OXA
                     beta-lactamase without subfamily"), and the neighbour family must not be called on the
                     evidence of the family that is really there. CARD's catch-all buckets (catch_all, e.g.
                     "OXA beta-lactamase without subfamily": 80 unrelated OXA sequences such as OXA-37, OXA-481
                     and OXA-1251) only get the peptides that no defined family claims; otherwise the bucket,
                     whose members span several subfamilies, takes the evidence of OXA-23-like and
                     OXA-51-like in A. baumannii. A protein listed in several families (TolC: ABC, MFS and RND
                     efflux) is a member of each, so its peptides count for each.
  call               family posterior >= threshold and coherence >= min_coherent_peptides.

Variant call (only for called families), separate from the family call: the variant has to explain the
family's evidence. Evidence = the confident peptides that only map to proteins of the family (CARD + its
proteome copies). Greedy parsimony over the groups of the family's CARD proteins:
  1. the group that covers the most of these peptides is the variant, if it is the only one with that
     coverage: then it has at least one confident peptide that every other variant lacks (a
     variant-specific peptide). Several groups with the same coverage -> "unresolved".
  2. its peptides are explained; another variant is added only if a group covers at least
     min_coherent_peptides of the peptides that are left (e.g. OXA-1 and OXA-9 in one sample), again only
     if it is the only group with that coverage.
Why coverage and not the posterior or a single unique peptide: a strong peptide shared by 80 TEM isoforms
splits its posterior over them, while a variant with one weak peptide of its own (TEM-208, PEP 0.0095)
would win although it lacks the family's strongest peptide; coverage counts the peptides a variant does
not have against it. A group's members have the same peptides and are reported together ("TEM-1 (+12)").
"""
import numpy as np
import pandas as pd

OUTPUT_COLUMNS = [
    "Family", "Family_Posterior", "Family_Call", "Coherent_Peptides", "Best_Isoform", "Best_Isoform_Posterior",
    "Groups_In_Graph", "Groups_GE_Threshold", "CARD_Proteins_In_Graph", "Proteome_Homologs", "Family_Peptides",
    "Family_Specific_Peptides", "Variant_Status", "Variant_Call", "Variant_Groups", "Variant_Members",
    "Variant_Posterior", "Variant_Explained_Peptides",
]


def family_calls(edges, posteriors, family_of, names, card_ids, crap_prefix="cRAP_", threshold=0.6,
                 confident_pep=0.01, min_coherent_peptides=3, homolog_min_peptides=3, homolog_min_shared=0.8,
                 catch_all=("without subfamily",)):
    """
    One sample. edges: Peptide, Protein_ID, PEP. posteriors: Protein_ID, Group_ID, Posterior_Probability
    (every protein of the graph). family_of: Protein_ID, Family (CARD proteins; a protein may belong to
    several families). names: {Protein_ID: gene name}. card_ids: Protein_IDs of all CARD proteins.
    catch_all: (parts of) family names of catch-all buckets, case-insensitive.
    Returns one row per family with at least one protein in the graph (OUTPUT_COLUMNS).
    """
    if edges.empty or family_of.empty:
        return pd.DataFrame(columns=OUTPUT_COLUMNS)
    peptides_of = edges.groupby("Protein_ID")["Peptide"].agg(set)
    proteins_of = edges.groupby("Peptide")["Protein_ID"].agg(frozenset)
    best_pep = edges.groupby("Peptide")["PEP"].min()
    confident = set(best_pep[best_pep <= confident_pep].index)
    group = dict(zip(posteriors["Protein_ID"], posteriors["Group_ID"]))
    post = dict(zip(posteriors["Protein_ID"], posteriors["Posterior_Probability"]))
    in_graph = set(peptides_of.index)
    # proteome proteins: neither CARD nor cRAP; candidates for copies/homologs of a CARD family
    proteome = [p for p in in_graph if p not in card_ids and not str(p).startswith(crap_prefix)]

    # pass 1: the proteins of every family (CARD + proteome copies) and its coherence before crediting
    fams = {}
    for family, fam in family_of.groupby("Family"):
        card = set(fam["Protein_ID"]) & in_graph
        if not card:
            continue
        card_peptides = set().union(*(peptides_of[p] for p in card))
        homologs = {p for p in proteome if len(peptides_of[p]) >= homolog_min_peptides
                    and len(peptides_of[p] & card_peptides) / len(peptides_of[p]) >= homolog_min_shared}
        members = card | homologs
        fams[family] = {"card": card, "homologs": homologs, "members": members,
                        "peptides": set().union(*(peptides_of[p] for p in members)),
                        "raw_coherence": max(len(peptides_of[p] & confident) for p in members)}

    # a confident peptide claimed by several families counts for the one(s) with the highest raw coherence;
    # catch-all buckets only when no defined family claims it
    is_bucket = {fam: any(c.lower() in str(fam).lower() for c in catch_all) for fam in fams}
    claimed = {}
    for family, f in fams.items():
        for pep in f["peptides"] & confident:
            claimed.setdefault(pep, []).append(family)
    credited = {}
    for pep, fs in claimed.items():
        fs = [fam for fam in fs if not is_bucket[fam]] or fs
        top = max(fams[fam]["raw_coherence"] for fam in fs)
        credited[pep] = {fam for fam in fs if fams[fam]["raw_coherence"] == top}

    # pass 2: family posterior, coherence, call and variants
    rows = []
    for family, f in fams.items():
        card, members = f["card"], f["members"]
        group_post = {group[p]: post[p] for p in members}     # a group counts once
        family_posterior = 1 - float(np.prod([1 - v for v in group_post.values()]))
        coherent = max(sum(family in credited[pep] for pep in peptides_of[p] & confident) for p in members)
        call = family_posterior >= threshold and coherent >= min_coherent_peptides

        card_groups = {}
        for p in card:
            card_groups.setdefault(group[p], set()).add(p)
        best_isoform = max(card, key=lambda p: (post[p], len(peptides_of[p])))
        specific = [pep for pep in f["peptides"] if proteins_of[pep] <= members]   # only map to the family

        # variants: greedy parsimony over the CARD groups on the family's confident, family-specific peptides
        variants, status = [], "no family call"
        if call:
            group_peptides = {g: set().union(*(peptides_of[p] for p in ps)) for g, ps in card_groups.items()}
            remaining = {pep for pep in specific if pep in confident}
            status = "unresolved"
            while remaining:
                coverage = {g: len(peps & remaining) for g, peps in group_peptides.items()}
                best = max(coverage.values())
                needed = 1 if not variants else min_coherent_peptides
                tied = [g for g, c in coverage.items() if c == best]
                if best < needed or len(tied) > 1:
                    break                      # nothing left to explain, or no single best variant
                g = tied[0]
                variants.append((post[next(iter(card_groups[g]))], g, card_groups[g], sorted(group_peptides[g] & remaining)))
                remaining -= group_peptides[g]
            if variants:
                status = "resolved"

        def label(g, ps):
            rep = g if g in ps else sorted(ps)[0]
            return names.get(rep, rep) + (f" (+{len(ps) - 1})" if len(ps) > 1 else "")

        rows.append({
            "Family": family,
            "Family_Posterior": family_posterior,
            "Family_Call": call,
            "Coherent_Peptides": coherent,
            "Best_Isoform": names.get(best_isoform, best_isoform),
            "Best_Isoform_Posterior": post[best_isoform],
            "Groups_In_Graph": len(card_groups),
            "Groups_GE_Threshold": sum(post[next(iter(ps))] >= threshold for ps in card_groups.values()),
            "CARD_Proteins_In_Graph": len(card),
            "Proteome_Homologs": ";".join(sorted(f["homologs"])),
            "Family_Peptides": len(f["peptides"]),
            "Family_Specific_Peptides": len(specific),
            "Variant_Status": status,
            "Variant_Call": "; ".join(label(g, ps) for _, g, ps, _ in variants),
            "Variant_Groups": len(variants),
            "Variant_Members": "; ".join(",".join(sorted(names.get(p, p) for p in ps)) for _, _, ps, _ in variants),
            "Variant_Posterior": variants[0][0] if variants else np.nan,
            "Variant_Explained_Peptides": "; ".join(",".join(own) for *_, own in variants),
        })
    return pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
