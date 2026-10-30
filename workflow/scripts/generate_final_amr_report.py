import pandas as pd
import numpy as np
from Bio import SeqIO
import re
import sys

def parse_card_annotations(card_fasta_path, log_file=None):
    def log_msg(msg):
        if log_file:
            log_file.write(msg + "\n")
    
    card_annotations = {}
    
    try:
        for record in SeqIO.parse(card_fasta_path, "fasta"):
            header = record.description
            raw_id = record.id  # e.g., "gb|ADB28892.1|ARO:3001705|OXA-72"
            
            # ROBUST FIX: Split by '|' and take the accession (index 1)
            parts = raw_id.split('|')
            if len(parts) >= 2:
                normalized_id = parts[1]  # This correctly becomes "ADB28892.1"
            else:
                normalized_id = raw_id
            
            # Extract ARO term
            aro_match = re.search(r'ARO:(\d+)', header)
            aro_id = f"ARO:{aro_match.group(1)}" if aro_match else None
            
            # Extract gene name
            gene_name = None
            if aro_match:
                after_aro = header[aro_match.end():]
                parts_after = after_aro.split('|')
                if len(parts_after) >= 2:
                    gene_name = parts_after[1].strip().split(' [')[0].strip()
            
            # Extract species
            species = None
            species_match = re.search(r'\[([^\]]+)\]', header)
            if species_match:
                species = species_match.group(1)
            
            card_annotations[normalized_id] = {
                'ARO_ID': aro_id,
                'Gene_Name': gene_name,
                'Species': species,
                'Full_Description': header
            }
            
        # Debug log
        if 'ADB28892.1' in card_annotations:
            log_msg(f"DEBUG SUCCESS: Found ADB28892.1 -> {card_annotations['ADB28892.1']}")
        else:
            log_msg("DEBUG FAIL: ADB28892.1 not found in parsed CARD annotations.")
            
    except Exception as e:
        log_msg(f"Warning: Could not parse CARD annotations: {e}")
    
    return card_annotations


def parse_protein_descriptions(fasta_path, log_file=None):
    """Parse protein descriptions from the consolidated FASTA file."""
    def log_msg(msg):
        if log_file:
            log_file.write(msg + "\n")
    
    protein_info = {}
    
    try:
        for record in SeqIO.parse(fasta_path, "fasta"):
            protein_info[record.id] = {
                'Protein_Name': record.description,
                'Sequence_Length': len(record.seq)
            }
        log_msg(f"Parsed {len(protein_info)} protein descriptions from FASTA")
    except Exception as e:
        log_msg(f"Warning: Could not parse FASTA descriptions: {e}")
    
    return protein_info


def identify_proteotypic_peptides(edges_df):
    """Identify peptides that are unique to a single protein."""
    peptide_counts = edges_df.groupby('Peptide')['Protein_ID'].nunique()
    proteotypic_peptides = set(peptide_counts[peptide_counts == 1].index)
    edges_df['Is_Proteotypic'] = edges_df['Peptide'].isin(proteotypic_peptides)
    return edges_df


def generate_final_amr_report(posteriors_path, edges_path, diann_report_path, 
                              fasta_path, card_db_path, sample_id, 
                              output_path, summary_path, log_path):
    """Generate a comprehensive, analysis-ready AMR report."""
    with open(log_path, 'w') as log:
        try:
            log.write(f"=== Generating Final AMR Report for Sample: {sample_id} ===\n\n")
            
            # 1. Load input data
            log.write("Loading input data...\n")
            posteriors_df = pd.read_parquet(posteriors_path)
            edges_df = pd.read_parquet(edges_path)
            diann_report = pd.read_parquet(diann_report_path)
            
            log.write(f"Loaded {len(posteriors_df)} proteins with posteriors\n")
            log.write(f"Loaded {len(edges_df)} peptide-protein edges\n")
            
            # 2. Parse CARD annotations
            log.write("\nParsing CARD database annotations...\n")
            card_annotations = parse_card_annotations(card_db_path, log)
            
            # 3. Parse protein descriptions
            log.write("\nParsing protein descriptions from FASTA...\n")
            protein_info = parse_protein_descriptions(fasta_path, log)
            
            # 4. Identify proteotypic peptides
            log.write("\nIdentifying proteotypic peptides...\n")
            edges_df = identify_proteotypic_peptides(edges_df)
            proteotypic_count = edges_df['Is_Proteotypic'].sum()
            log.write(f"Found {proteotypic_count} proteotypic peptide-protein edges\n")
            
            # 5. Aggregate peptide evidence per protein
            log.write("\nAggregating peptide evidence per protein...\n")
            
            peptide_counts = edges_df.groupby('Protein_ID').agg({
                'Peptide': 'count',
                'Is_Proteotypic': 'sum',
                'PEP': 'mean',
                'Intensity': ['mean', 'sum']
            }).reset_index()
            
            peptide_counts.columns = ['Protein_ID', 'Total_Peptides', 'Proteotypic_Peptides', 
                                     'Mean_PEP', 'Mean_Intensity', 'Total_Intensity']
            
            peptide_lists = edges_df.groupby('Protein_ID')['Peptide'].apply(
                lambda x: ';'.join(sorted(x.unique()))
            ).reset_index()
            peptide_lists.columns = ['Protein_ID', 'Peptide_Sequences']
            
            # 6. Merge data
            log.write("\nMerging data into final report...\n")
            
            final_df = posteriors_df.merge(peptide_counts, on='Protein_ID', how='left')
            final_df = final_df.merge(peptide_lists, on='Protein_ID', how='left')
            
            # Add CARD annotations
            log.write("\nAdding CARD annotations...\n")
            card_df = pd.DataFrame([
                {'Protein_ID': k, **v} for k, v in card_annotations.items()
            ])
            
            log.write(f"Created CARD dataframe with {len(card_df)} rows\n")
            log.write(f"Sample Protein_IDs in CARD df: {card_df['Protein_ID'].head(10).tolist()}\n")
            
            # Check for OXA-72 before merge
            if 'ADB28892.1' in card_df['Protein_ID'].values:
                log.write("DEBUG: ADB28892.1 is in CARD dataframe before merge\n")
            else:
                log.write("DEBUG: ADB28892.1 is NOT in CARD dataframe before merge\n")
            
            final_df = final_df.merge(card_df, on='Protein_ID', how='left')
            
            # Check if OXA-72 got the annotation after merge
            oxa72_check = final_df[final_df['Protein_ID'] == 'ADB28892.1']
            if not oxa72_check.empty:
                log.write(f"\nDEBUG: After merge, OXA-72 row:\n")
                log.write(f"  ARO_ID: {oxa72_check['ARO_ID'].values[0]}\n")
                log.write(f"  Gene_Name: {oxa72_check['Gene_Name'].values[0]}\n")
            
            # Add protein descriptions
            info_df = pd.DataFrame([
                {'Protein_ID': k, **v} for k, v in protein_info.items()
            ])
            final_df = final_df.merge(info_df, on='Protein_ID', how='left')
            
            # 7. Add derived metrics
            log.write("\nCalculating derived metrics...\n")
            
            final_df['Confidence_Category'] = pd.cut(
                final_df['Posterior_Probability'],
                bins=[0, 0.3, 0.6, 0.9, 1.0],
                labels=['Low', 'Medium', 'High', 'Very High']
            )
            
            final_df['Is_AMR_Candidate'] = final_df['ARO_ID'].notna()
            
            # Handle potential division by zero or NaN in Total_Peptides
            final_df['Evidence_Score'] = (
                final_df['Posterior_Probability'] * 
                np.log1p(final_df['Total_Intensity'].fillna(0)) * 
                (1 + final_df['Proteotypic_Peptides'].fillna(0) / final_df['Total_Peptides'].replace(0, 1))
            )
            
            # 8. Sort by evidence strength
            final_df = final_df.sort_values('Evidence_Score', ascending=False)
            
            # 9. Select columns
            output_columns = [
                'Sample_ID', 'Protein_ID', 'Protein_Name', 'Gene_Name', 'ARO_ID',
                'Species', 'Posterior_Probability', 'Confidence_Category',
                'Evidence_Score', 'Is_AMR_Candidate', 'Total_Peptides', 
                'Proteotypic_Peptides', 'Mean_PEP', 'Mean_Intensity', 'Total_Intensity',
                'Peptide_Sequences', 'Sequence_Length', 'Full_Description'
            ]
            
            available_columns = [col for col in output_columns if col in final_df.columns]
            final_df = final_df[available_columns]
            
            # 10. Save final report
            final_df.to_parquet(output_path, index=False)
            log.write(f"\nFinal report saved to: {output_path}\n")
            
            # 11. Generate summary
            log.write("\n=== Generating Summary Statistics ===\n")
            
            summary_stats = {
                'Sample_ID': sample_id,
                'Total_Proteins_Inferred': len(final_df),
                'Proteins_High_Confidence': len(final_df[final_df['Posterior_Probability'] >= 0.6]),
                'Proteins_Very_High_Confidence': len(final_df[final_df['Posterior_Probability'] >= 0.9]),
                'AMR_Candidates': len(final_df[final_df['Is_AMR_Candidate']]),
                'AMR_High_Confidence': len(final_df[(final_df['Is_AMR_Candidate']) & 
                                                    (final_df['Posterior_Probability'] >= 0.6)]),
                'Total_Peptides_Evidence': edges_df['Peptide'].nunique(),
                'Proteotypic_Peptides': edges_df[edges_df['Is_Proteotypic']]['Peptide'].nunique(),
                'Mean_Posterior': float(final_df['Posterior_Probability'].mean()),
                'Median_Posterior': float(final_df['Posterior_Probability'].median()),
                'Max_Posterior': float(final_df['Posterior_Probability'].max())
            }
            
            summary_df = pd.DataFrame([summary_stats])
            summary_df.to_csv(summary_path, sep='\t', index=False)
            log.write(f"Summary saved to: {summary_path}\n")
            
            # 12. Log detailed summary
            log.write("\n=== Final Report Summary ===\n")
            for key, value in summary_stats.items():
                log.write(f"{key}: {value}\n")
            
            # Top AMR candidates
            amr_candidates = final_df[final_df['Is_AMR_Candidate']].head(20)
            if len(amr_candidates) > 0:
                log.write("\n=== Top 20 AMR Candidates ===\n")
                for _, row in amr_candidates.iterrows():
                    log.write(f"{row['Protein_ID']}: {row.get('Gene_Name', 'N/A')} "
                             f"(P={row['Posterior_Probability']:.3f}, "
                             f"Peptides={row['Total_Peptides']}, "
                             f"ARO={row.get('ARO_ID', 'N/A')})\n")
            
            log.write("\n=== Final AMR Report Generation Completed Successfully ===\n")
            
        except Exception as e:
            error_msg = f"ERROR: Final report generation failed. {str(e)}\n"
            log.write(error_msg)
            import traceback
            log.write(traceback.format_exc())
            print(error_msg, file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    generate_final_amr_report(
        posteriors_path=snakemake.input.posteriors,
        edges_path=snakemake.input.edges,
        diann_report_path=snakemake.input.diann_report,
        fasta_path=snakemake.input.fasta,
        card_db_path=snakemake.input.card_db,
        sample_id=snakemake.wildcards.sample,
        output_path=snakemake.output.final_report,
        summary_path=snakemake.output.summary,
        log_path=snakemake.log[0]
    )