import pandas as pd
import numpy as np
import os
import re
import sys

def aggregate_all_samples(reports, species_path, master_parquet, master_tsv, 
                          sample_summary_path, threshold, log_path):
    """Aggregate all per-sample AMR reports into a master report."""
    with open(log_path, 'w') as log:
        try:
            log.write(f"=== Aggregating AMR Reports Across All Samples ===\n\n")
            
            # 1. Species per sample (metadata, else Aim 1; see sample_species.py)
            # dtype=str: sample IDs such as 1005 or 2-10 must stay text to match the file names
            species = pd.read_csv(species_path, sep='\t', dtype=str).fillna('')
            log.write(f"Species of {len(species)} samples: {species['Species_Source'].value_counts().to_dict()}\n")
            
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
            # inference without grouping (noisy_or: legacy): every protein is its own group
            if 'Group_ID' not in amr_df.columns:
                amr_df['Group_ID'] = amr_df['Protein_ID']
            amr_df['Group_ID'] = amr_df['Group_ID'].fillna(amr_df['Protein_ID'])
            log.write(f"Filtered to {len(amr_df)} AMR candidate rows\n")
            
            if amr_df.empty:
                log.write("WARNING: No AMR candidates found across all samples.\n")
            
            # 4. Classification from CARD's curation (aro_index.tsv, added in generate_final_amr_report):
            #    AMR_Family = AMR Gene Family, AMR_Class = Resistance Mechanism
            log.write("\nUsing CARD's AMR gene family and resistance mechanism...\n")
            amr_df['AMR_Family'] = amr_df['AMR_Family'].fillna('Unknown')
            amr_df['AMR_Class'] = amr_df['Resistance_Mechanism'].fillna('Unknown')
            
            # 5. Add evidence quality flag
            amr_df['Evidence_Quality'] = amr_df.apply(
                lambda row: 'Proteotypic' if row['Proteotypic_Peptides'] > 0 else 'Shared',
                axis=1
            )
            
            # 6. Add confidence flag
            amr_df['Is_High_Confidence'] = amr_df['Posterior_Probability'] >= threshold
            
            # 7. Species of the sample (wet-lab metadata, else the Aim 1 result)
            amr_df = amr_df.merge(
                species[['Sample_ID', 'full_species_name', 'Species_TaxID', 'Species_Source']],
                on='Sample_ID',
                how='left'
            )
            
            # 8. Select and reorder columns for master report
            master_columns = [
                'Sample_ID', 'full_species_name', 'Species_TaxID', 'Species_Source',
                'Protein_ID', 'Group_ID', 'Group_Size', 'Gene_Name', 'AMR_Family', 'AMR_Class', 'Drug_Class', 'ARO_ID',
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
                    # groups of indistinguishable proteins count once: all members of a group carry the group's
                    # posterior, counting members would count e.g. 200 identical CTX-M isoforms as 200 detections
                    'AMR_Groups_In_Graph': sample_data['Group_ID'].nunique(),
                    'High_Confidence_AMR_Groups': sample_data[sample_data['Is_High_Confidence']]['Group_ID'].nunique(),
                    'AMR_Classes_Detected': '; '.join(sorted(sample_data['AMR_Class'].unique())),
                    'Top_AMR_Groups': '; '.join(   # the 5 best groups, by their representative gene
                        sample_data.drop_duplicates('Group_ID').nlargest(5, 'Posterior_Probability')['Gene_Name'].astype(str).tolist()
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
            hc = master_df[master_df['Is_High_Confidence']]
            log.write(f"Total high-confidence AMR detections: {hc[['Sample_ID', 'Group_ID']].drop_duplicates().shape[0]} "
                      f"groups of indistinguishable proteins ({len(hc)} CARD proteins)\n")
            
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
        species_path=snakemake.input.species,
        master_parquet=snakemake.output.master_report,
        master_tsv=snakemake.output.master_tsv,
        sample_summary_path=snakemake.output.sample_summary,
        threshold=float(snakemake.params.threshold),
        log_path=snakemake.log[0]
    )