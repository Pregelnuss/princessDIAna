"""
All species identification results in one table. If metadata is given, every result is compared
with the Confirmed_TaxID: it agrees when one TaxID lies in the lineage of the other
(e.g. inferred Citrobacter freundii vs. metadata Citrobacter freundii complex).
"""
import sys

import pandas as pd

from taxonomy import Taxonomy

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

summary = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in snakemake.input.taxa], ignore_index=True)
summary["used_for_aim2"] = summary["method"] == snakemake.params.aim2_method

metadata = snakemake.params.metadata
if metadata:
    tax = Taxonomy(snakemake.input.nodes, snakemake.input.names, snakemake.input.merged)
    summary["metadata_taxid"] = summary["sample"].map(metadata).fillna("")
    summary["metadata_name"] = summary["metadata_taxid"].map(lambda t: tax.name.get(tax.resolve(t), "") if t else "")
    summary["agrees_with_metadata"] = [
        tax.related(inferred, expected) if expected else pd.NA
        for inferred, expected in zip(summary["taxid"], summary["metadata_taxid"])
    ]

    for method, group in summary.groupby("method"):
        checked = group["agrees_with_metadata"].dropna()
        print(f"{method}: {int(checked.sum())}/{len(checked)} samples agree with the metadata")

summary.sort_values(["sample", "method"]).to_csv(snakemake.output[0], sep="\t", index=False)
