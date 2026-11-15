"""
Species of every sample for the reports and plots, from the metadata when the sample is listed there,
otherwise from the Aim 1 result (the method whose TaxID drives the targeted search).

Output columns:
  Sample_ID, full_species_name, Species_TaxID, Species_Source ("metadata", "Aim 1 (<method>)" or "unknown"),
  Metadata_TaxID, Metadata_Name, Aim1_TaxID, Aim1_Name (both sources side by side, empty if missing)
"""
import os
import sys

import pandas as pd

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

samples = list(snakemake.params.samples)

# Metadata: Sample_ID, Confirmed_TaxID and optionally full_species_name (column names case-insensitive)
metadata = {}
if snakemake.input.metadata and open(snakemake.input.metadata).read().strip():
    df = pd.read_csv(snakemake.input.metadata, sep="\t", dtype=str).fillna("")
    cols = {c.strip().lower(): c for c in df.columns}
    sample_col = next(cols[c] for c in ["sample_id", "sample", "sampleid"] if c in cols)
    taxid_col = next(cols[c] for c in ["confirmed_taxid", "taxid", "tax_id"] if c in cols)
    name_col = next((cols[c] for c in ["full_species_name", "species", "species_name"] if c in cols), None)
    names = {}
    if name_col is None and snakemake.input.get("names"):
        # no species names in the metadata: scientific names of the TaxIDs from the NCBI taxonomy
        with open(snakemake.input.names) as f:
            for line in f:
                fields = line.split("\t|\t")
                if fields[3].startswith("scientific name"):
                    names[fields[0]] = fields[1]
    for _, row in df.iterrows():
        sample = row[sample_col].strip()
        for ext in (".raw", ".mzML", ".d"):
            sample = sample[: -len(ext)] if sample.endswith(ext) else sample
        taxid = row[taxid_col].strip()
        if not sample or not taxid:
            continue
        name = row[name_col].strip() if name_col else names.get(taxid, "")
        metadata[sample] = (taxid, name or f"TaxID {taxid}")

# Aim 1: taxon.tsv of the method used for the targeted search
aim1 = {}
for path in snakemake.input.aim1:
    t = pd.read_csv(path, sep="\t", dtype=str).iloc[0]
    aim1[t["sample"]] = (t["taxid"], t["name"], t["method"])

rows = []
for s in samples:
    m = metadata.get(s, ("", ""))
    a = aim1.get(s, ("", "", ""))
    if s in metadata:
        taxid, name, source = m[0], m[1], "metadata"
    elif s in aim1:
        taxid, name, source = a[0], a[1], f"Aim 1 ({a[2]})"
    else:
        taxid, name, source = "", "unknown", "unknown"
    rows.append({"Sample_ID": s, "full_species_name": name, "Species_TaxID": taxid, "Species_Source": source,
                 "Metadata_TaxID": m[0], "Metadata_Name": m[1], "Aim1_TaxID": a[0], "Aim1_Name": a[1]})

out = pd.DataFrame(rows)
os.makedirs(os.path.dirname(snakemake.output.species), exist_ok=True)
out.to_csv(snakemake.output.species, sep="\t", index=False)
print(out.to_string(index=False))
