"""
Helpers shared by the AMR visualisation scripts: protein IDs, the gene families of interest from the
config, sample order and the local factor graph of a protein.
"""
import re

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd

from protein_ids import accession


def display_names(report):
    """{Protein_ID: name} from a final AMR report: CARD gene name, else the UniProt GN=, else the accession."""
    names = {}
    for pid, gene, desc in report[["Protein_ID", "Gene_Name", "Protein_Name"]].itertuples(index=False):
        if isinstance(gene, str) and gene:
            names[pid] = gene
        else:
            gn = re.search(r"\bGN=(\S+)", desc) if isinstance(desc, str) else None
            names[pid] = gn.group(1) if gn else accession(pid)
    return names


def read_reports(paths):
    """{sample: (posteriors, names)} from the per-sample final AMR reports."""
    out = {}
    for path in paths:
        r = pd.read_parquet(path, columns=["Protein_ID", "Posterior_Probability", "Gene_Name", "Protein_Name"])
        sample = path.split("/")[-1].replace("_final_amr_report.parquet", "")
        out[sample] = (dict(zip(r["Protein_ID"], r["Posterior_Probability"])), display_names(r))
    return out


def read_edges(paths):
    """{sample: edge list} from the per-sample bipartite graphs."""
    return {path.split("/")[-1].replace("_edges.parquet", ""): pd.read_parquet(path) for path in paths}


def shorten(text, n=60):
    text = str(text)
    return text if len(text) <= n else text[: n - 1] + "…"


def slug(text):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(text)).strip("_")


###
### Gene families of interest
###

def parse_families(entries):
    """
    Config list -> [(label, [patterns])]. An entry is a name ("OXA") or a group with its own label
    ({"Carbapenemases": ["KPC", "NDM"]}).
    """
    groups = []
    for entry in entries or []:
        if isinstance(entry, dict):
            for label, patterns in entry.items():
                groups.append((str(label), [str(p) for p in (patterns if isinstance(patterns, list) else [patterns])]))
        else:
            groups.append((str(entry), [str(entry)]))
    return groups


def matches(pattern, gene_name, gene_family):
    """
    Case-insensitive. A pattern matches the gene name as a prefix not followed by a digit
    ("OXA" -> OXA-23, "van" -> vanA, but "OXA-48" not -> OXA-481), or the CARD AMR Gene Family
    as a whole word or phrase ("OXA-48" -> "OXA-48-like beta-lactamase", "TEM" not -> "system").
    """
    p = re.escape(pattern)
    if gene_name and re.match(rf"{p}(?![0-9])", str(gene_name), re.I):
        return True
    return bool(gene_family) and re.search(rf"(?<![A-Za-z0-9]){p}(?![A-Za-z0-9])", str(gene_family), re.I) is not None


def assign_families(df, groups):
    """
    Rows of df (needs Gene_Name and AMR_Family) that belong to a family of interest, with the column
    Family_Group. A protein in several groups (OXA-48 in "OXA" and "Carbapenemases") appears once per group.
    """
    parts = []
    for label, patterns in groups:
        mask = df.apply(lambda r: any(matches(p, r.get("Gene_Name"), r.get("AMR_Family")) for p in patterns), axis=1)
        if mask.any():
            parts.append(df[mask].assign(Family_Group=label))
    if not parts:
        return df.iloc[0:0].assign(Family_Group=pd.Series(dtype=str))
    return pd.concat(parts, ignore_index=True)


###
### Samples
###

def sample_order(df):
    """Samples sorted by species, then by sample ID; returns [(sample, species)]."""
    pairs = df[["Sample_ID", "full_species_name"]].drop_duplicates().fillna({"full_species_name": "unknown"})
    pairs = pairs.sort_values(["full_species_name", "Sample_ID"])
    return list(pairs.itertuples(index=False, name=None))


def sample_label(sample, species):
    return f"{sample} ({species})"


###
### Local factor graph
###

def local_factor_graph(edges, posteriors, names, target, max_proteins=12):
    """
    Subgraph around one protein: its peptides and every other protein that shares one of them.
    edges: Peptide, Protein_ID, PEP of one sample; posteriors / names: {Protein_ID: value}.
    The other proteins are limited to the max_proteins with the most shared peptides.
    """
    peptides = edges.loc[edges["Protein_ID"] == target, ["Peptide", "PEP"]].drop_duplicates("Peptide")
    neighbours = edges[edges["Peptide"].isin(peptides["Peptide"]) & (edges["Protein_ID"] != target)]
    keep = neighbours["Protein_ID"].value_counts().head(max_proteins).index
    n_hidden = neighbours["Protein_ID"].nunique() - len(keep)

    G = nx.Graph()
    for protein in [target, *keep]:
        G.add_node(protein, kind="protein", posterior=posteriors.get(protein, float("nan")),
                   label=names.get(protein) or accession(protein), target=protein == target)
    for pep, pep_pep in peptides.itertuples(index=False):
        sharing = edges.loc[edges["Peptide"] == pep, "Protein_ID"].nunique()
        G.add_node(pep, kind="peptide", pep=pep_pep, shared=sharing > 1)
        G.add_edge(target, pep)
    for pep, protein in neighbours[neighbours["Protein_ID"].isin(keep)][["Peptide", "Protein_ID"]].itertuples(index=False):
        G.add_edge(protein, pep)
    return G, n_hidden


def draw_local_factor_graph(G, ax, title, n_hidden=0, cmap="viridis"):
    """Proteins as squares coloured by posterior, peptides as circles coloured by 1 - PEP."""
    proteins = [n for n, d in G.nodes(data=True) if d["kind"] == "protein"]
    peptides = [n for n, d in G.nodes(data=True) if d["kind"] == "peptide"]
    # proteins on the left, peptides on the right: a readable bipartite drawing
    pos = nx.bipartite_layout(G, proteins, align="vertical", scale=1)
    norm = plt.Normalize(0, 1)

    nx.draw_networkx_edges(G, pos, ax=ax, edge_color="#999999", width=0.8)
    nx.draw_networkx_nodes(G, pos, nodelist=proteins, ax=ax, node_shape="s", node_size=500,
                           node_color=[G.nodes[n]["posterior"] for n in proteins], cmap=cmap, vmin=0, vmax=1,
                           edgecolors=["#E69F00" if G.nodes[n]["target"] else "black" for n in proteins],
                           linewidths=[2.5 if G.nodes[n]["target"] else 0.8 for n in proteins])
    nx.draw_networkx_nodes(G, pos, nodelist=peptides, ax=ax, node_shape="o", node_size=120,
                           node_color=[1 - G.nodes[n]["pep"] for n in peptides], cmap="Greys", vmin=0, vmax=1,
                           edgecolors=["#56B4E9" if G.nodes[n]["shared"] else "black" for n in peptides], linewidths=1.2)
    for n in proteins:
        x, y = pos[n]
        p = G.nodes[n]["posterior"]
        ax.text(x - 0.08, y, f"{G.nodes[n]['label']}  P={p:.2f}", ha="right", va="center", fontsize=7,
                fontweight="bold" if G.nodes[n]["target"] else "normal")
    for n in peptides:
        x, y = pos[n]
        ax.text(x + 0.06, y, n, ha="left", va="center", fontsize=6, family="monospace")

    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    ax.figure.colorbar(sm, ax=ax, fraction=0.03, pad=0.25, label="Protein posterior probability")
    note = f"  (+{n_hidden} more proteins not shown)" if n_hidden else ""
    ax.set_title(f"{title}\nsquares: proteins (orange frame: target), circles: peptides "
                 f"(dark: low PEP, light blue frame: shared){note}", fontsize=9)
    ax.margins(x=0.45, y=0.05)
    ax.axis("off")
