"""Protein IDs as DIA-NN reports them (no plotting dependencies, used by the inference and plotting scripts)."""


def accession(protein_id):
    """sp|P0A7V0|RS2_ECOLI -> P0A7V0, gb|ADB28892.1|ARO:3001705|OXA-72 -> ADB28892.1, others unchanged."""
    parts = str(protein_id).split("|")
    return parts[1] if len(parts) >= 3 else str(protein_id)
