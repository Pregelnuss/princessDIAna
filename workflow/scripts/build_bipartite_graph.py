import pandas as pd
import sys
import os
from collections import defaultdict

from protein_ids import accession


def read_fasta(fasta_path):
    """(header ID, sequence) of every FASTA record."""
    rid, seq = None, []
    with open(fasta_path) as f:
        for line in f:
            if line.startswith('>'):
                if rid is not None:
                    yield rid, ''.join(seq)
                rid, seq = line[1:].split()[0] if line[1:].split() else '', []
            else:
                seq.append(line.strip())
    if rid is not None:
        yield rid, ''.join(seq)


def tryptic(seq, start, length):
    """Peptide at seq[start:start + length] is cleaved after K/R (or at the protein N-term, also after Met excision)."""
    before = start == 0 or (start == 1 and seq[0] == 'M') or seq[start - 1] in 'KR'
    after = start + length == len(seq) or seq[start + length - 1] in 'KR'
    return before and after


def remap_proteins(peptides, fasta_path, known_ids, table, k=7):
    """
    {normalised peptide: protein IDs}: every protein whose sequence contains the peptide at a tryptic site
    once mass-equivalent residues are made identical (table, e.g. I -> L, N -> D, Q -> E). DIA-NN's
    Protein.Ids treat KLLTGELLTIASR and KLLTGELLTLASR as different peptides, although MS cannot tell them
    apart, which makes single isoforms look uniquely identified. IDs as DIA-NN writes them (known_ids).
    """
    index = defaultdict(list)
    for pep in peptides:
        index[pep[:k]].append(pep)
    hits = defaultdict(set)
    for rid, seq in read_fasta(fasta_path):
        pid = accession(rid) if accession(rid) in known_ids else rid
        norm = seq.translate(table)
        for i in range(len(norm) - k + 1):
            for pep in index.get(norm[i:i + k], ()):
                if norm.startswith(pep, i) and tryptic(seq, i, len(pep)):
                    hits[pep].add(pid)
    return hits


def build_bipartite_graph(report_path, fasta_path, output_path, sample_id, log_path, equivalent_residues=()):
    """
    Build a bipartite graph edge list from DIA-NN 2.x parquet report.
    """
    with open(log_path, 'w') as log:
        try:
            log.write(f"Starting bipartite graph construction for sample: {sample_id}\n")
            log.write(f"Input report: {report_path}\n")
            
            # 1. Read the DIA-NN 2.x parquet report
            df = pd.read_parquet(report_path)
            log.write(f"Loaded {len(df)} total precursors from report\n")
            
            # 2. Load consolidated FASTA IDs to filter (Bulletproof parser)
            valid_proteins = set()
            with open(fasta_path, 'r') as f:
                for line in f:
                    if line.startswith('>'):
                        header = line[1:].strip()
                        parts = header.split()
                        if not parts:
                            continue
                        
                        # Add the full ID part (e.g., sp|P0A0C1|AACA_STAAU)
                        full_id = parts[0]
                        valid_proteins.add(full_id)
                        
                        # If it's a UniProt format (sp|accession|entry_name), add the components
                        if '|' in full_id:
                            uniprot_parts = full_id.split('|')
                            if len(uniprot_parts) >= 3:
                                valid_proteins.add(uniprot_parts[1]) # Accession (e.g., P0A0C1)
                                valid_proteins.add(uniprot_parts[2]) # Entry name (e.g., AACA_STAAU)
                        
                        # Extract Gene Name if present (e.g., GN=aacA-aphD)
                        for p in parts:
                            if p.startswith('GN='):
                                valid_proteins.add(p[3:])
                                
            log.write(f"Loaded {len(valid_proteins)} valid protein ID variants from FASTA\n")
            
            # 3. Filter DIA-NN report to valid proteins ONLY
            # Cast to string to avoid AttributeError if NaNs are present
            df['Protein.Ids'] = df['Protein.Ids'].astype(str)
            
            initial_count = len(df)
            df = df[df['Protein.Ids'].apply(lambda x: any(p in valid_proteins for p in x.split(';')))]
            log.write(f"Filtered to {len(df)} precursors matching valid proteins (from {initial_count})\n")

            # 4. Filter for 1% precursor FDR
            initial_fdr_count = len(df)
            df = df[df['Q.Value'] <= 0.01].copy()
            log.write(f"Filtered to {len(df)} precursors at 1% FDR (from {initial_fdr_count})\n")
            
            if df.empty:
                log.write("WARNING: No precursors passed filters. Creating empty edge list.\n")
                empty_df = pd.DataFrame(columns=[
                    'Sample_ID', 'Peptide', 'Protein_ID', 'PEP', 'Intensity'
                ])
                empty_df.to_parquet(output_path, index=False)
                log.write(f"Empty edge list saved to: {output_path}\n")
                return

            # 4b. Mass-equivalent residues (I/L always; deamidated N/Q look like D/E): peptides are merged
            #     and mapped to proteins again, so a peptide that only differs by such residues is shared
            if equivalent_residues:
                table = str.maketrans({pair[0]: pair[1] for pair in equivalent_residues})
                df['Norm'] = df['Stripped.Sequence'].str.translate(table)
                known_ids = {p for ids in df['Protein.Ids'] for p in ids.split(';')}
                hits = remap_proteins(set(df['Norm']), fasta_path, known_ids, table)
                missing = sum(1 for n, ids in zip(df['Norm'], df['Protein.Ids']) if not set(ids.split(';')) <= hits.get(n, set()))
                before = df['Protein.Ids'].str.count(';').sum() + len(df)
                df['Protein.Ids'] = df['Norm'].map(lambda n: ';'.join(sorted(hits.get(n, ()))))
                # label of a merged peptide: the sequence DIA-NN identified with the best PEP
                best = df.sort_values('PEP').drop_duplicates('Norm').set_index('Norm')['Stripped.Sequence']
                df['Stripped.Sequence'] = df['Norm'].map(best)
                after = df['Protein.Ids'].str.count(';').sum() + len(df)
                log.write(f"Equivalent residues {list(equivalent_residues)}: {df['Norm'].nunique()} peptides, "
                          f"precursor-protein mappings {before} -> {after}; "
                          f"{missing} precursors lost a DIA-NN protein (should be 0)\n")
                df = df[df['Protein.Ids'] != '']

            # 5. Extract relevant columns
            required_cols = ['Stripped.Sequence', 'Protein.Ids', 'PEP', 'Precursor.Quantity']
            missing_cols = [col for col in required_cols if col not in df.columns]
            
            if missing_cols:
                raise ValueError(f"Missing required columns in DIA-NN report: {missing_cols}")
            
            # 6. Split Protein.Ids into individual protein IDs
            log.write("Splitting Protein.Ids column into individual protein mappings...\n")
            df['Protein_ID'] = df['Protein.Ids'].str.split(';')
            
            # 7. Explode the dataframe to create bipartite edges
            log.write("Exploding dataframe to create peptide-protein edges...\n")
            df_exploded = df.explode('Protein_ID')
            
            # 8. Select and rename columns for the edge list
            edges_df = df_exploded[[
                'Stripped.Sequence', 
                'Protein_ID', 
                'PEP', 
                'Precursor.Quantity'
            ]].copy()
            
            edges_df.columns = ['Peptide', 'Protein_ID', 'PEP', 'Intensity']
            edges_df['Sample_ID'] = sample_id
            
            # 9. Clean up the data
            edges_df = edges_df.dropna(subset=['Protein_ID'])
            edges_df = edges_df[edges_df['Protein_ID'] != '']
            
            # One edge per peptide-protein pair: the precursors of a peptide (charge states, modified
            # forms) are merged, keeping the best (lowest) PEP and the summed intensity
            initial_edges = len(edges_df)
            edges_df = edges_df.groupby(['Peptide', 'Protein_ID', 'Sample_ID'], as_index=False).agg(
                PEP=('PEP', 'min'), Intensity=('Intensity', 'sum'))
            log.write(f"Merged {initial_edges - len(edges_df)} duplicate edges (best PEP, summed intensity)\n")
            
            # 10. Reorder columns for clarity
            edges_df = edges_df[['Sample_ID', 'Peptide', 'Protein_ID', 'PEP', 'Intensity']]
            
            # 11. Save as parquet
            edges_df.to_parquet(output_path, index=False)
            
            # 12. Log summary statistics
            unique_peptides = edges_df['Peptide'].nunique()
            unique_proteins = edges_df['Protein_ID'].nunique()
            unique_edges = len(edges_df)
            
            log.write(f"\n=== Bipartite Graph Summary ===\n")
            log.write(f"Sample ID: {sample_id}\n")
            log.write(f"Unique peptides: {unique_peptides}\n")
            log.write(f"Unique proteins: {unique_proteins}\n")
            log.write(f"Total edges: {unique_edges}\n")
            
            if unique_peptides > 0:
                log.write(f"Average proteins per peptide: {unique_edges / unique_peptides:.2f}\n")
                
            log.write(f"\nEdge list saved to: {output_path}\n")
            log.write("Bipartite graph construction completed successfully.\n")
            
        except Exception as e:
            error_msg = f"ERROR: Failed to build bipartite graph. {str(e)}\n"
            log.write(error_msg)
            print(error_msg, file=sys.stderr)
            sys.exit(1)

# Snakemake integration
if __name__ == "__main__":
    build_bipartite_graph(
        report_path=snakemake.input.report,
        fasta_path=snakemake.input.fasta,
        output_path=snakemake.output.edges,
        sample_id=snakemake.wildcards.sample,
        log_path=snakemake.log[0],
        equivalent_residues=snakemake.params.equivalent_residues
    )