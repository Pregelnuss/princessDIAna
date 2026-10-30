import pandas as pd
import os
import json
from collections import defaultdict

metadata = snakemake.input.metadata
mzml_dir = snakemake.input.mzml_dir
out_tsv = snakemake.output.validated_tsv
out_json = snakemake.output.grouped_json

# 1. Load metadata
df = pd.read_csv(metadata, sep='\t')
required_cols = {'Sample_ID', 'Confirmed_TaxID'}
if not required_cols.issubset(df.columns):
    raise ValueError(f"Metadata must contain columns: {required_cols}")

# 2. Validate mzML existence
valid_rows = []
for _, row in df.iterrows():
    sample_id = str(row['Sample_ID']).strip()
    mzml_path = os.path.join(mzml_dir, f"{sample_id}.mzML")
    if os.path.exists(mzml_path):
        valid_rows.append(row)
    else:
        print(f"WARNING: Skipping {sample_id}, mzML not found at {mzml_path}")

valid_df = pd.DataFrame(valid_rows)
valid_df.to_csv(out_tsv, sep='\t', index=False)

# 3. Group by Confirmed_TaxID
grouped = defaultdict(list)
for _, row in valid_df.iterrows():
    grouped[str(row['Confirmed_TaxID']).strip()].append(str(row['Sample_ID']).strip())

with open(out_json, 'w') as f:
    json.dump(grouped, f, indent=2)