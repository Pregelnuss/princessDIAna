import pandas as pd
import sys
from datetime import datetime

def generate_master_summary(master_report_path, summary_report_path, 
                           amr_class_path, top_genes_path, 
                           species_summary_path, high_conf_path, log_path):
    """Generate comprehensive summary reports from master AMR report."""
    
    with open(log_path, 'w') as log:
        try:
            log.write(f"Starting master summary generation\n")
            log.write(f"Input: {master_report_path}\n")
            
            # Load the master report
            master = pd.read_parquet(master_report_path)
            log.write(f"Loaded {len(master)} AMR detections\n")
            
            # Initialize summary report
            summary_lines = []
            summary_lines.append("=" * 80)
            summary_lines.append("AMR DETECTION SUMMARY REPORT")
            summary_lines.append(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
            summary_lines.append("=" * 80)
            summary_lines.append("")
            
            # 1. Overall statistics
            high_conf = master[master['Is_High_Confidence'] == True]
            
            summary_lines.append("OVERALL STATISTICS")
            summary_lines.append("-" * 80)
            summary_lines.append(f"Total samples processed: {master['Sample_ID'].nunique()}")
            # Counts are groups of indistinguishable proteins per sample (a group counts once): its members all
            # carry the group's posterior, counting them would make e.g. 200 identical CTX-M isoforms 200 detections
            n_groups = lambda d: d[['Sample_ID', 'Group_ID']].drop_duplicates().shape[0]
            summary_lines.append("(detections = groups of indistinguishable proteins per sample; CARD proteins in brackets)")
            summary_lines.append(f"Total AMR detections: {n_groups(master)} ({len(master)})")
            summary_lines.append(f"Total high-confidence detections (posterior ≥ {snakemake.params.threshold}): "
                                 f"{n_groups(high_conf)} ({len(high_conf)})")
            summary_lines.append(f"Unique AMR genes detected (names of all group members): {master['Gene_Name'].nunique()}")
            summary_lines.append(f"Unique AMR genes with high confidence (names of all group members): {high_conf['Gene_Name'].nunique()}")
            summary_lines.append(f"Unique AMR classes detected: {master['AMR_Class'].nunique()}")
            summary_lines.append("")
            
            # 2. AMR class distribution
            summary_lines.append("AMR CLASS DISTRIBUTION")
            summary_lines.append("-" * 80)
            class_counts = master.groupby('AMR_Class').agg({
                'Gene_Name': 'nunique',
                'Sample_ID': lambda x: x.nunique(),
                'Posterior_Probability': 'mean'
            }).rename(columns={
                'Gene_Name': 'Unique_Genes',
                'Sample_ID': 'Samples_Detected',
                'Posterior_Probability': 'Mean_Posterior'
            }).sort_values('Unique_Genes', ascending=False)
            
            class_counts.to_csv(amr_class_path, sep='\t')
            log.write(f"Saved AMR class distribution to {amr_class_path}\n")
            
            summary_lines.append(f"{'AMR Class':<40} {'Unique Genes':>15} {'Samples':>10} {'Mean Posterior':>15}")
            summary_lines.append("-" * 80)
            for amr_class, row in class_counts.iterrows():
                summary_lines.append(f"{amr_class:<40} {int(row['Unique_Genes']):>15} "
                                   f"{int(row['Samples_Detected']):>10} {row['Mean_Posterior']:>15.3f}")
            summary_lines.append("")
            
            # 3. Top AMR genes by detection frequency
            summary_lines.append("TOP 30 MOST FREQUENTLY DETECTED AMR GENES")
            summary_lines.append("-" * 80)
            gene_freq = master.groupby('Gene_Name').agg({
                'Sample_ID': 'nunique',
                'AMR_Class': 'first',
                'Posterior_Probability': 'mean'
            }).rename(columns={
                'Sample_ID': 'Samples_Detected',
                'AMR_Class': 'AMR_Class',
                'Posterior_Probability': 'Mean_Posterior'
            }).sort_values('Samples_Detected', ascending=False).head(30)
            
            gene_freq.to_csv(top_genes_path, sep='\t')
            log.write(f"Saved top AMR genes to {top_genes_path}\n")
            
            summary_lines.append(f"{'Gene Name':<25} {'AMR Class':<30} {'Samples':>10} {'Mean Posterior':>15}")
            summary_lines.append("-" * 80)
            for gene, row in gene_freq.iterrows():
                summary_lines.append(f"{gene:<25} {row['AMR_Class']:<30} "
                                   f"{int(row['Samples_Detected']):>10} {row['Mean_Posterior']:>15.3f}")
            summary_lines.append("")
            
            # 4. Per-species AMR profile
            summary_lines.append("AMR DETECTION BY SPECIES")
            summary_lines.append("-" * 80)
            species_summary = master.groupby('full_species_name').agg({
                'Sample_ID': 'nunique',
                'Gene_Name': 'nunique',
                'Is_High_Confidence': 'sum',
                'Posterior_Probability': 'mean'
            }).rename(columns={
                'Sample_ID': 'Samples_With_Detection',
                'Gene_Name': 'Unique_AMR_Genes',
                'Is_High_Confidence': 'High_Conf_Detections',
                'Posterior_Probability': 'Mean_Posterior'
            }).sort_values('High_Conf_Detections', ascending=False)
            
            species_summary.to_csv(species_summary_path, sep='\t')
            log.write(f"Saved species summary to {species_summary_path}\n")
            
            summary_lines.append(f"{'Species':<35} {'Samples':>10} {'Unique Genes':>15} {'High Conf':>12} {'Mean Posterior':>15}")
            summary_lines.append("-" * 80)
            for species, row in species_summary.iterrows():
                summary_lines.append(f"{species:<35} {int(row['Samples_With_Detection']):>10} "
                                   f"{int(row['Unique_AMR_Genes']):>15} "
                                   f"{int(row['High_Conf_Detections']):>12} "
                                   f"{row['Mean_Posterior']:>15.3f}")
            summary_lines.append("")
            
            # 5. Save high-confidence AMR genes
            high_conf_sorted = high_conf.sort_values(
                ['Sample_ID', 'Posterior_Probability'], 
                ascending=[True, False]
            )
            high_conf_sorted.to_csv(high_conf_path, sep='\t', index=False)
            log.write(f"Saved high-confidence AMR genes to {high_conf_path}\n")
            
            summary_lines.append("HIGH-CONFIDENCE AMR DETECTIONS")
            summary_lines.append("-" * 80)
            summary_lines.append(f"Total high-confidence detections (groups): {n_groups(high_conf)}")
            summary_lines.append(f"Unique genes with high confidence: {high_conf['Gene_Name'].nunique()}")
            summary_lines.append(f"Samples with at least one high-confidence detection: {high_conf['Sample_ID'].nunique()}")
            summary_lines.append("")
            summary_lines.append("Detailed high-confidence AMR genes saved to:")
            summary_lines.append(f"  {high_conf_path}")
            summary_lines.append("")
            
            # 6. Evidence quality breakdown
            summary_lines.append("EVIDENCE QUALITY BREAKDOWN")
            summary_lines.append("-" * 80)
            evidence_counts = master.groupby('Evidence_Quality').agg({
                'Gene_Name': 'nunique',
                'Sample_ID': 'nunique'
            }).rename(columns={
                'Gene_Name': 'Unique_Genes',
                'Sample_ID': 'Samples'
            })
            
            summary_lines.append(f"{'Evidence Type':<20} {'Unique Genes':>15} {'Samples':>10}")
            summary_lines.append("-" * 80)
            for evidence_type, row in evidence_counts.iterrows():
                summary_lines.append(f"{evidence_type:<20} {int(row['Unique_Genes']):>15} {int(row['Samples']):>10}")
            summary_lines.append("")
            
            # 7. Summary footer
            summary_lines.append("=" * 80)
            summary_lines.append("DETAILED DATA FILES")
            summary_lines.append("=" * 80)
            summary_lines.append(f"Master AMR report (TSV): {master_report_path.replace('.parquet', '.tsv')}")
            summary_lines.append(f"Master AMR report (Parquet): {master_report_path}")
            summary_lines.append(f"AMR class distribution: {amr_class_path}")
            summary_lines.append(f"Top AMR genes: {top_genes_path}")
            summary_lines.append(f"Species summary: {species_summary_path}")
            summary_lines.append(f"High-confidence AMR genes: {high_conf_path}")
            summary_lines.append("=" * 80)
            
            # Write summary report
            with open(summary_report_path, 'w') as summary_file:
                summary_file.write('\n'.join(summary_lines))
            
            log.write(f"Saved summary report to {summary_report_path}\n")
            log.write("Master summary generation completed successfully\n")
            
        except Exception as e:
            error_msg = f"ERROR: Master summary generation failed: {str(e)}\n"
            log.write(error_msg)
            import traceback
            log.write(traceback.format_exc())
            print(error_msg, file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    generate_master_summary(
        master_report_path=snakemake.input.master_report,
        summary_report_path=snakemake.output.summary_report,
        amr_class_path=snakemake.output.amr_class_distribution,
        top_genes_path=snakemake.output.top_amr_genes,
        species_summary_path=snakemake.output.species_summary,
        high_conf_path=snakemake.output.high_confidence_amr,
        log_path=snakemake.log[0]
    )