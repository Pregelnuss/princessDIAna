"""
Dominant taxon of a sample from Philosopher's peptide.tsv (Aim 1, pass 1).

Every FDR-filtered peptide is mapped to all proteins it occurs in (Protein + Mapped Proteins),
the proteins to their OX= TaxID from the FASTA headers, and the TaxIDs to the configured rank
(default: species) via the NCBI taxonomy. A peptide whose proteins all fall into one taxon is
specific for it; the taxon with the most specific peptides is reported.
"""
import re
import sys
from collections import defaultdict

import pandas as pd

from taxonomy import Taxonomy

sys.stderr = sys.stdout = open(snakemake.log[0], "w")


def accession(protein_id):
    """sp|P0A7V0|RS2_ECOLI -> P0A7V0, anything else stays as it is."""
    parts = protein_id.split("|")
    return parts[1] if len(parts) >= 3 else protein_id


def read_fasta_taxids(fasta_path):
    """{accession: OX TaxID or None} for the proteins of the pass-1 target database."""
    ox_re = re.compile(r"\sOX=(\d+)")
    acc2ox = {}
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                header = line[1:].rstrip()
                match = ox_re.search(header)
                acc2ox[accession(header.split()[0])] = match.group(1) if match else None
    return acc2ox


def main():
    sample = snakemake.wildcards.sample
    method = snakemake.wildcards.method
    rank = snakemake.params.rank

    tax = Taxonomy(snakemake.input.nodes, snakemake.input.names, snakemake.input.merged)
    acc2ox = read_fasta_taxids(snakemake.input.fasta)
    print(f"{len(acc2ox)} target proteins in the pass-1 database")

    peptides = pd.read_csv(snakemake.input.peptide, sep="\t", dtype=str).fillna("")
    print(f"{len(peptides)} peptides after FDR filtering")

    specific_peptides = defaultdict(int)
    specific_psms = defaultdict(int)
    all_peptides = defaultdict(int)
    shared_score = defaultdict(float)   # each peptide split equally between its taxa
    n_contaminant = n_unassigned = n_specific = 0

    for _, row in peptides.iterrows():
        proteins = [row["Protein"]] + [p.strip() for p in row["Mapped Proteins"].split(",") if p.strip()]
        # Philosopher adds its contaminants (keratins, BSA, trypsin, ...) without a prefix,
        # so every protein that is not in the downloaded target database is one
        if any(accession(p) not in acc2ox for p in proteins):
            n_contaminant += 1
            continue

        taxa = set()
        unresolved = False   # a protein without a taxon at this rank makes the peptide non-specific
        for protein in proteins:
            ox = acc2ox.get(accession(protein))
            taxon = tax.at_rank(ox, rank) if ox else None
            if taxon is None:
                unresolved = True
            else:
                taxa.add(taxon)

        if not taxa:
            n_unassigned += 1
            continue

        for taxon in taxa:
            all_peptides[taxon] += 1
            shared_score[taxon] += 1 / len(taxa)
        if len(taxa) == 1 and not unresolved:
            taxon = next(iter(taxa))
            specific_peptides[taxon] += 1
            specific_psms[taxon] += int(row["Spectral Count"] or 0)
            n_specific += 1

    print(f"{n_contaminant} contaminant peptides, {n_unassigned} peptides without a {rank}-level taxon, "
          f"{n_specific} {rank}-specific peptides")

    if not all_peptides:
        raise ValueError(f"No peptide of sample {sample} ({method}) could be assigned to a taxon, "
                         "the species cannot be identified.")

    taxa_df = pd.DataFrame({
        "taxid": list(all_peptides),
        "name": [tax.name.get(t, "") for t in all_peptides],
        "specific_peptides": [specific_peptides[t] for t in all_peptides],
        "specific_psms": [specific_psms[t] for t in all_peptides],
        "all_peptides": [all_peptides[t] for t in all_peptides],
        "shared_score": [round(shared_score[t], 2) for t in all_peptides],
    })
    taxa_df["fraction_specific"] = (taxa_df["specific_peptides"] / max(n_specific, 1)).round(4)
    taxa_df = taxa_df.sort_values(["specific_peptides", "shared_score"], ascending=False)
    taxa_df.insert(0, "rank", rank)
    taxa_df.to_csv(snakemake.output.taxa, sep="\t", index=False)

    top = taxa_df.iloc[0]
    second = taxa_df.iloc[1] if len(taxa_df) > 1 else None
    confident = (top["specific_peptides"] >= snakemake.params.min_specific_peptides
                 and top["fraction_specific"] >= snakemake.params.min_fraction)

    pd.DataFrame([{
        "sample": sample,
        "method": method,
        "taxid": top["taxid"],
        "name": top["name"],
        "specific_peptides": top["specific_peptides"],
        "fraction_specific": top["fraction_specific"],
        "confident": confident,
        "second_taxid": second["taxid"] if second is not None else "",
        "second_name": second["name"] if second is not None else "",
        "second_specific_peptides": second["specific_peptides"] if second is not None else 0,
        "filtered_peptides": len(peptides),
        "specific_peptides_total": n_specific,
    }]).to_csv(snakemake.output.taxon, sep="\t", index=False)

    print(f"Dominant {rank}: {top['name']} ({top['taxid']}), {top['specific_peptides']} specific peptides, "
          f"fraction {top['fraction_specific']}, confident: {confident}")
    if not confident:
        print("WARNING: low confidence, check taxa.tsv before trusting the targeted search for this sample.")


main()
