import pandas as pd
import numpy as np
import os
import re
import sys

def classify_amr_class(gene_name):
    """
    Classify an AMR gene into a resistance mechanism class based on its name.
    """
    if pd.isna(gene_name) or gene_name == '':
        return 'Unknown'
    
    gene_upper = gene_name.upper()
    
    # Beta-lactamases
    if any(x in gene_upper for x in ['OXA', 'ADC', 'TEM', 'SHV', 'CTX-M', 'KPC', 
                                      'NDM', 'IMP', 'VIM', 'BIC', 'GES', 'SME',
                                      'PER', 'VEB', 'SPM', 'GIM', 'SIM', 'BEL',
                                      'CMY', 'DHA', 'FOX', 'MOX', 'ACC', 'MIR']):
        return 'Beta-lactamase'
    
    # Aminoglycoside modifying enzymes
    if any(x in gene_upper for x in ['AAC', 'APH', 'ANT']):
        return 'Aminoglycoside modifying enzyme'
    
    # Efflux pumps / components
    if any(x in gene_upper for x in ['ADE', 'MEX', 'ACR', 'EMF', 'CRA', 'AMV',
                                      'MEF', 'TET', 'QAC']):
        return 'Efflux pump'
    
    # Sulfonamide resistance
    if 'SUL' in gene_upper or 'DFR' in gene_upper:
        return 'Sulfonamide/Trimethoprim resistance'
    
    # Quinolone resistance
    if any(x in gene_upper for x in ['QNR', 'AAC(6)-IB-CR', 'CRP']):
        return 'Quinolone resistance'
    
    # Chloramphenicol
    if 'CAT' in gene_upper or 'CML' in gene_upper:
        return 'Chloramphenicol resistance'
    
    # Glycopeptide
    if any(x in gene_upper for x in ['VAN', 'TEG']):
        return 'Glycopeptide resistance'
    
    # Macrolide
    if any(x in gene_upper for x in ['ERM', 'MSR']):
        return 'Macrolide resistance'
    
    # Colistin
    if any(x in gene_upper for x in ['MCR', 'ARM']):
        return 'Colistin resistance'
    
    return 'Other'


def extract_family(gene_name):
    """Extract the AMR gene family prefix (e.g., OXA-72 -> OXA)."""
    if pd.isna(gene_name) or gene_name == '':
        return 'Unknown'
    match = re.match(r'^([A-Za-z\-]+)', gene_name)
    return match.group(1) if match else gene_name


def aggregate_all_samples(reports, metadata_path, master_parquet, master_tsv, 
                          sample_summary_path, log_path):
    """Aggregate all per-sample AMR reports into a master report."""
    with open(log_path, 'w') as log:
        try:
            log.write(f"=== Aggregating AMR Reports Across All Samples ===\n\n")
            
            # 1. Load metadata
            metadata = pd.read_csv(metadata_path, sep='\t')
            log.write(f"Loaded metadata for {len(metadata)} samples\n")
            
            # 2. Load and concatenate all final reports
            all_dfs = []
            sample_names = []
            
            for report_path in reports:
                df = pd.read_parquet(report_path)
                # Extract sample ID from filename
                sample_id = os.path.basename(report_path).replace('_final_amr_report.parquet', '')
                df['Sample_ID'] = sample_id
                all_dfs.append(df)
                sample_names.append(sample_id)
                log.write(f"Loaded {sample_id}: {len(df)} proteins\n")
            
            combined_df = pd.concat(all_dfs, ignore_index=True)
            log.write(f"\nCombined dataframe: {len(combined_df)} rows across {len(sample_names)} samples\n")
            
            # 3. Filter to AMR candidates only
            amr_df = combined_df[combined_df['Is_AMR_Candidate'] == True].copy()
            log.write(f"Filtered to {len(amr_df)} AMR candidate rows\n")
            
            if amr_df.empty:
                log.write("WARNING: No AMR candidates found across all samples.\n")
            
            # 4. Add classification columns
            log.write("\nClassifying AMR genes by resistance mechanism...\n")
            amr_df['AMR_Class'] = amr_df['Gene_Name'].apply(classify_amr_class)
            amr_df['AMR_Family'] = amr_df['Gene_Name'].apply(extract_family)
            
            # 5. Add evidence quality flag
            amr_df['Evidence_Quality'] = amr_df.apply(
                lambda row: 'Proteotypic' if row['Proteotypic_Peptides'] > 0 else 'Shared',
                axis=1
            )
            
            # 6. Add confidence flag
            amr_df['Is_High_Confidence'] = amr_df['Posterior_Probability'] >= 0.6
            
            # 7. Merge with metadata to get wet-lab confirmed species
            amr_df = amr_df.merge(
                metadata[['Sample_ID', 'full_species_name', 'Confirmed_TaxID']],
                on='Sample_ID',
                how='left'
            )
            
            # 8. Select and reorder columns for master report
            master_columns = [
                'Sample_ID', 'full_species_name', 'Confirmed_TaxID',
                'Protein_ID', 'Gene_Name', 'AMR_Family', 'AMR_Class', 'ARO_ID',
                'Species', 'Posterior_Probability', 'Is_High_Confidence',
                'Evidence_Quality', 'Total_Peptides', 'Proteotypic_Peptides',
                'Mean_PEP', 'Total_Intensity', 'Peptide_Sequences'
            ]
            
            available_columns = [c for c in master_columns if c in amr_df.columns]
            master_df = amr_df[available_columns].copy()
            
            # 9. Sort by sample, then by posterior probability (descending)
            master_df = master_df.sort_values(
                ['Sample_ID', 'Posterior_Probability'],
                ascending=[True, False]
            )
            
            # 10. Save master report
            master_df.to_parquet(master_parquet, index=False)
            master_df.to_csv(master_tsv, sep='\t', index=False)
            log.write(f"\nMaster report saved to:\n  {master_parquet}\n  {master_tsv}\n")
            
            # 11. Generate per-sample summary
            log.write("\n=== Generating Sample-Level Summary ===\n")
            
            summary_rows = []
            for sample_id in sorted(master_df['Sample_ID'].unique()):
                sample_data = master_df[master_df['Sample_ID'] == sample_id]
                species = sample_data['full_species_name'].iloc[0] if 'full_species_name' in sample_data.columns else 'Unknown'
                
                summary_rows.append({
                    'Sample_ID': sample_id,
                    'Species': species,
                    'Total_AMR_Genes_Detected': sample_data['Gene_Name'].nunique(),
                    'High_Confidence_AMR_Genes': sample_data[sample_data['Is_High_Confidence']]['Gene_Name'].nunique(),
                    'AMR_Classes_Detected': '; '.join(sorted(sample_data['AMR_Class'].unique())),
                    'Top_AMR_Genes': '; '.join(
                        sample_data.nlargest(5, 'Posterior_Probability')['Gene_Name'].tolist()
                    ),
                    'Total_Peptides_Evidence': int(sample_data['Total_Peptides'].sum()),
                    'Proteotypic_Peptides_Evidence': int(sample_data['Proteotypic_Peptides'].sum()),
                    'Mean_Posterior': float(sample_data['Posterior_Probability'].mean()),
                    'Max_Posterior': float(sample_data['Posterior_Probability'].max())
                })
            
            summary_df = pd.DataFrame(summary_rows)
            summary_df.to_csv(sample_summary_path, sep='\t', index=False)
            log.write(f"Sample-level summary saved to: {sample_summary_path}\n")
            
            # 12. Log overall statistics
            log.write("\n=== Overall Statistics ===\n")
            log.write(f"Total samples processed: {len(sample_names)}\n")
            log.write(f"Total unique AMR genes detected: {master_df['Gene_Name'].nunique()}\n")
            log.write(f"Total unique AMR classes detected: {master_df['AMR_Class'].nunique()}\n")
            log.write(f"Total high-confidence AMR detections: {master_df['Is_High_Confidence'].sum()}\n")
            
            log.write("\n=== AMR Class Distribution ===\n")
            class_counts = master_df.groupby('AMR_Class')['Gene_Name'].nunique().sort_values(ascending=False)
            for amr_class, count in class_counts.items():
                log.write(f"  {amr_class}: {count} unique genes\n")
            
            log.write("\n=== Aggregation Completed Successfully ===\n")
            
        except Exception as e:
            error_msg = f"ERROR: Aggregation failed. {str(e)}\n"
            log.write(error_msg)
            import traceback
            log.write(traceback.format_exc())
            print(error_msg, file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    aggregate_all_samples(
        reports=snakemake.input.reports,
        metadata_path=snakemake.input.metadata,
        master_parquet=snakemake.output.master_report,
        master_tsv=snakemake.output.master_tsv,
        sample_summary_path=snakemake.output.sample_summary,
        log_path=snakemake.log[0]
    )