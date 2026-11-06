import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import networkx as nx
import os
import sys
import re

from amr_plotting import local_factor_graph, draw_local_factor_graph, read_edges, read_reports

# ============================================================
# HELPER FUNCTIONS
# ============================================================

def _extract_amr_family(gene_name):
    """Extracts broad AMR family (e.g., 'OXA' from 'OXA-23', 'Qnr' from 'QnrA')."""
    if pd.isna(gene_name) or str(gene_name).strip() == '':
        return 'Unknown'
    gene = str(gene_name).strip().upper()
    
    if gene.startswith('CTX-M'):
        return 'CTX-M'
    if "AAC(6')" in gene or gene.startswith('AAC(6)-'):
        return 'AAC(6)'
    if gene.startswith('OKP-A'):
        return 'OKP-A'
    
    match = re.match(r'^([A-Z]+)', gene)
    return match.group(1) if match else gene

def _extract_amr_isoform(gene_name):
    """Extracts full isoform (e.g., 'OXA-23', 'QnrA', 'CTX-M-15')."""
    if pd.isna(gene_name) or str(gene_name).strip() == '':
        return 'Unknown'
    return str(gene_name).strip().upper()

def _ensure_columns(df):
    """Safely derive missing columns to prevent KeyError crashes."""
    if 'Is_AMR_Candidate' not in df.columns:
        df['Is_AMR_Candidate'] = df['ARO_ID'].notna() if 'ARO_ID' in df.columns else False
    
    if 'Is_High_Confidence' not in df.columns:
        if 'Confidence_Category' in df.columns:
            df['Is_High_Confidence'] = df['Confidence_Category'].isin(['High', 'Very High'])
        elif 'Posterior_Probability' in df.columns:
            df['Is_High_Confidence'] = df['Posterior_Probability'] >= 0.6
        else:
            df['Is_High_Confidence'] = False
    
    # AMR_Family (CARD AMR Gene Family) and AMR_Class (CARD Resistance Mechanism) come from the master
    # report; the gene name prefix is only a fallback for reports made without CARD's aro_index.tsv
    if 'Gene_Name' in df.columns:
        if 'AMR_Family' not in df.columns:
            df['AMR_Family'] = df['Gene_Name'].apply(_extract_amr_family)
        df['AMR_Isoform'] = df['Gene_Name'].apply(_extract_amr_isoform)
    else:
        df['AMR_Family'] = df.get('AMR_Family', 'Unknown')
        df['AMR_Isoform'] = 'Unknown'
    
    if 'AMR_Class' not in df.columns:
        df['AMR_Class'] = df['AMR_Family']
    
    if 'full_species_name' not in df.columns:
        df['full_species_name'] = df['Species'] if 'Species' in df.columns else 'Unknown_Species'
    
    return df

def _create_placeholder(output_path, message):
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.figure(figsize=(4, 4))
    plt.text(0.5, 0.5, message, ha='center', va='center', fontsize=12)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()

def _calculate_heatmap_size(n_rows, n_cols, row_height=0.35, col_width=0.4, min_w=12, min_h=8):
    """Dynamically calculates figure size to prevent squishing and misalignment."""
    h = max(min_h, n_rows * row_height)
    w = max(min_w, n_cols * col_width)
    return (w, h)

# ============================================================
# PLOTTING FUNCTIONS
# ============================================================

def plot_amr_heatmap(df, output_path):
    """Replicates Figure 4 concept: AMR gene family detection by species."""
    df = _ensure_columns(df)
    hc_df = df[df['Is_High_Confidence'] == True]
    pivot = hc_df.groupby(['AMR_Family', 'full_species_name']).size().unstack(fill_value=0)
    
    if pivot.empty:
        _create_placeholder(output_path, "No high-confidence data for heatmap.")
        return

    figsize = _calculate_heatmap_size(len(pivot), len(pivot.columns))
    plt.figure(figsize=figsize)
    
    ax = sns.heatmap(pivot, annot=True, fmt='d', cmap='YlGnBu', 
                     cbar_kws={'label': 'High-Confidence Detections'}, linewidths=0.5)
    
    plt.title('High-Confidence AMR Gene Family Detection by Species', fontsize=14, pad=15)
    plt.ylabel('AMR Gene Family', fontsize=12, labelpad=10)
    plt.xlabel('Species', fontsize=12, labelpad=10)
    
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, va='center', ha='right', fontsize=10)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right', fontsize=10)
    plt.subplots_adjust(left=0.25, bottom=0.2) 
    
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()

def plot_class_distribution(df, output_path):
    """Bar plot of AMR class distribution."""
    df = _ensure_columns(df)
    class_counts = df[df['Is_High_Confidence']].groupby('AMR_Class').size().reset_index(name='Count')
    class_counts = class_counts.sort_values('Count', ascending=False)
    
    if class_counts.empty:
        _create_placeholder(output_path, "No high-confidence data for class distribution.")
        return
    
    plt.figure(figsize=(10, 6))
    sns.barplot(data=class_counts, x='Count', y='AMR_Class', hue='AMR_Class', palette='viridis', legend=False)
    plt.title('Distribution of High-Confidence AMR Classes', fontsize=14)
    plt.xlabel('Number of Detections', fontsize=12)
    plt.ylabel('AMR Class', fontsize=12)
    plt.tight_layout()
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()

def plot_local_factor_graph(df, edges_by_sample, posteriors_by_sample, output_path):
    """
    Real local factor graph of the most ambiguous high-confidence AMR protein: the high-confidence AMR
    protein with the most peptides shared with other proteins, all its peptides and the proteins sharing them.
    """
    df = _ensure_columns(df)
    df['Total_Peptides'] = pd.to_numeric(df['Total_Peptides'], errors='coerce').fillna(0)
    df['Proteotypic_Peptides'] = pd.to_numeric(df['Proteotypic_Peptides'], errors='coerce').fillna(0)
    df['Shared_Peptides'] = df['Total_Peptides'] - df['Proteotypic_Peptides']

    candidates = df[(df['Is_AMR_Candidate'] == True) & (df['Is_High_Confidence'] == True)]
    if candidates.empty:
        candidates = df[df['Is_AMR_Candidate'] == True]
    if candidates.empty:
        _create_placeholder(output_path, "No AMR candidates for factor graph.")
        return
    target_row = candidates.sort_values(['Shared_Peptides', 'Posterior_Probability'], ascending=False).iloc[0]
    sample = target_row['Sample_ID']
    posteriors, names = posteriors_by_sample[sample]

    G, n_hidden = local_factor_graph(edges_by_sample[sample], posteriors, names, target_row['Protein_ID'])
    fig, ax = plt.subplots(figsize=(11, max(5, 0.35 * G.number_of_nodes())))
    draw_local_factor_graph(G, ax, f"Local factor graph: {target_row.get('Gene_Name')} "
                                   f"({target_row['Protein_ID']}) in sample {sample}", n_hidden)
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    fig.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close(fig)

def plot_class_distribution_log(df, output_path):
    """Log-scale bar plot of AMR class distribution."""
    df = _ensure_columns(df)
    class_counts = df[df['Is_High_Confidence']].groupby('AMR_Class').size().reset_index(name='Count')
    class_counts = class_counts.sort_values('Count', ascending=False)
    
    if class_counts.empty:
        _create_placeholder(output_path, "No high-confidence data for log distribution.")
        return
    
    plt.figure(figsize=(12, 7))
    plt.barh(class_counts['AMR_Class'], class_counts['Count'], color='steelblue')
    plt.xscale('symlog', linthresh=1)
    plt.xlabel('Number of Detections (log scale)', fontsize=12)
    plt.ylabel('AMR Class', fontsize=12)
    plt.title('High-Confidence AMR Class Distribution (Log Scale)', fontsize=14)
    plt.gca().invert_yaxis()
    plt.tight_layout()
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()

def plot_amr_heatmap_clean(df, output_path):
    """Heatmap without annotations, with clearly distinct cells."""
    df = _ensure_columns(df)
    hc_df = df[df['Is_High_Confidence'] == True]
    pivot = hc_df.groupby(['AMR_Family', 'full_species_name']).size().unstack(fill_value=0)
    
    if pivot.empty:
        _create_placeholder(output_path, "No high-confidence data for clean heatmap.")
        return
    
    figsize = _calculate_heatmap_size(len(pivot), len(pivot.columns))
    plt.figure(figsize=figsize)
    
    ax = sns.heatmap(pivot, annot=False, cmap='YlGnBu', linewidths=1.5, linecolor='white',
                     cbar_kws={'label': 'High-Confidence Detections'})
    
    plt.title('AMR Gene Family Detection by Species (Clean View)', fontsize=14, pad=15)
    plt.ylabel('AMR Gene Family', fontsize=12, labelpad=10)
    plt.xlabel('Species', fontsize=12, labelpad=10)
    
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, va='center', ha='right', fontsize=10)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right', fontsize=10)
    plt.subplots_adjust(left=0.25, bottom=0.2)
    
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()

def generate_amr_variants_table(df, output_path):
    """Generates a CSV table of AMR isoforms detected per species."""
    df = _ensure_columns(df)
    hc_df = df[df['Is_High_Confidence'] == True]
    
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    
    if hc_df.empty:
        with open(output_path, 'w') as f:
            f.write("Species,AMR_Isoform,AMR_Family,Detection_Count\n")
        return
    
    variant_table = hc_df.groupby(['full_species_name', 'AMR_Isoform', 'AMR_Family']).size().reset_index(name='Detection_Count')
    variant_table = variant_table.sort_values(['full_species_name', 'Detection_Count'], ascending=[True, False])
    
    variant_table.to_csv(output_path, index=False)
    print(f"AMR variants table saved to {output_path}")

def plot_amr_isoform_heatmap_clean(df, output_path):
    """Clean heatmap of AMR isoforms (subfamilies) by species - TOP 50 only."""
    df = _ensure_columns(df)
    hc_df = df[df['Is_High_Confidence'] == True]
    
    top_isoforms = hc_df['AMR_Isoform'].value_counts().head(50).index.tolist()
    hc_df_filtered = hc_df[hc_df['AMR_Isoform'].isin(top_isoforms)]
    pivot = hc_df_filtered.groupby(['AMR_Isoform', 'full_species_name']).size().unstack(fill_value=0)
    
    if pivot.empty:
        _create_placeholder(output_path, "No high-confidence AMR isoform data for heatmap.")
        return
    
    figsize = _calculate_heatmap_size(len(pivot), len(pivot.columns), row_height=0.4)
    plt.figure(figsize=figsize)
    
    ax = sns.heatmap(pivot, annot=False, cmap='YlGnBu', linewidths=1.5, linecolor='white',
                     cbar_kws={'label': 'High-Confidence Detections'})
    
    plt.title('Top 50 AMR Isoform Detection by Species (Clean View)', fontsize=14, pad=15)
    plt.ylabel('AMR Isoform', fontsize=12, labelpad=10)
    plt.xlabel('Species', fontsize=12, labelpad=10)
    
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, va='center', ha='right', fontsize=8)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right', fontsize=10)
    plt.subplots_adjust(left=0.3, bottom=0.2)
    
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()

def plot_amr_heatmap_per_sample(df, output_path):
    """Heatmap of AMR families per sample with species info."""
    df = _ensure_columns(df)
    hc_df = df[df['Is_High_Confidence'] == True]
    
    if hc_df.empty:
        _create_placeholder(output_path, "No high-confidence data for per-sample heatmap.")
        return
    
    hc_df = hc_df.copy()
    hc_df['Sample_Label'] = hc_df['Sample_ID'].astype(str).str[:15] + '\n(' + hc_df['full_species_name'].astype(str) + ')'
    
    pivot = hc_df.groupby(['AMR_Family', 'Sample_Label']).size().unstack(fill_value=0)
    
    if pivot.empty:
        _create_placeholder(output_path, "No high-confidence data for per-sample heatmap.")
        return
    
    species_order = pivot.columns.str.extract(r'\((.*?)\)')[0].unique()
    sample_order = []
    for species in sorted(species_order):
        species_samples = [col for col in pivot.columns if f'({species})' in col]
        sample_order.extend(sorted(species_samples))
    pivot = pivot[sample_order]
    
    figsize = _calculate_heatmap_size(len(pivot), len(pivot.columns), col_width=0.6)
    plt.figure(figsize=figsize)
    
    ax = sns.heatmap(pivot, annot=False, cmap='YlGnBu', linewidths=1.5, linecolor='white',
                     cbar_kws={'label': 'High-Confidence Detections'})
    
    plt.title('AMR Gene Family Detection per Sample', fontsize=14, pad=15)
    plt.ylabel('AMR Gene Family', fontsize=12, labelpad=10)
    plt.xlabel('Sample (Species)', fontsize=12, labelpad=10)
    
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, va='center', ha='right', fontsize=10)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=90, ha='center', va='top', fontsize=7)
    plt.subplots_adjust(left=0.25, bottom=0.3)
    
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()

def plot_amr_isoform_heatmap_per_sample(df, output_path):
    """Heatmap of top 50 AMR isoforms per sample with species info."""
    df = _ensure_columns(df)
    hc_df = df[df['Is_High_Confidence'] == True]
    
    if hc_df.empty:
        _create_placeholder(output_path, "No high-confidence data for per-sample isoform heatmap.")
        return
    
    top_isoforms = hc_df['AMR_Isoform'].value_counts().head(50).index.tolist()
    hc_df_filtered = hc_df[hc_df['AMR_Isoform'].isin(top_isoforms)].copy()
    
    if hc_df_filtered.empty:
        _create_placeholder(output_path, "No high-confidence isoform data for per-sample heatmap.")
        return
    
    hc_df_filtered['Sample_Label'] = (
        hc_df_filtered['Sample_ID'].astype(str).str[:15] + '\n(' + 
        hc_df_filtered['full_species_name'].astype(str) + ')'
    )
    
    pivot = hc_df_filtered.groupby(['AMR_Isoform', 'Sample_Label']).size().unstack(fill_value=0)
    
    if pivot.empty:
        _create_placeholder(output_path, "No high-confidence isoform data for per-sample heatmap.")
        return
    
    species_order = pivot.columns.str.extract(r'\((.*?)\)')[0].unique()
    sample_order = []
    for species in sorted(species_order):
        species_samples = [col for col in pivot.columns if f'({species})' in col]
        sample_order.extend(sorted(species_samples))
    pivot = pivot[sample_order]
    pivot = pivot.loc[pivot.sum(axis=1).sort_values(ascending=False).index]
    
    figsize = _calculate_heatmap_size(len(pivot), len(pivot.columns), row_height=0.4, col_width=0.6)
    plt.figure(figsize=figsize)
    
    ax = sns.heatmap(pivot, annot=False, cmap='YlGnBu', linewidths=1.0, linecolor='white',
                     cbar_kws={'label': 'High-Confidence Detections'})
    
    plt.title('Top 50 AMR Isoform Detection per Sample', fontsize=14, pad=15)
    plt.ylabel('AMR Isoform', fontsize=12, labelpad=10)
    plt.xlabel('Sample (Species)', fontsize=12, labelpad=10)
    
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0, va='center', ha='right', fontsize=8)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=90, ha='center', va='top', fontsize=7)
    plt.subplots_adjust(left=0.3, bottom=0.3)
    
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()

def diagnose_other_amr_class(df, output_path):
    """Isolates and analyzes rows where AMR_Class is 'Other' to trace its origin."""
    df = _ensure_columns(df)
    
    other_mask = df['AMR_Class'].astype(str).str.strip().str.lower() == 'other'
    other_df = df[other_mask & (df['Is_High_Confidence'] == True)].copy()
    
    if other_df.empty:
        print("No high-confidence 'Other' AMR classes found.")
        return
        
    print(f"\n=== DIAGNOSING 'OTHER' AMR CLASS ===")
    print(f"Total high-confidence rows in 'Other' category: {len(other_df)}")
    
    id_cols = [col for col in ['ARO_Name', 'Gene_Name', 'ARO_ID', 'AMR_Family'] if col in other_df.columns]
    
    if not id_cols:
        print("No identifying columns found to break down the 'Other' category.")
        return
        
    breakdown = other_df.groupby(id_cols).size().reset_index(name='Count')
    breakdown = breakdown.sort_values('Count', ascending=False)
    
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    breakdown.to_csv(output_path, index=False)
    print(f"Full breakdown saved to: {output_path}")
    
    print("\nTop 10 contributors to 'Other' AMR class:")
    print(breakdown.head(10).to_string(index=False))
    print("=== END DIAGNOSTIC ===\n")

# ============================================================
# MAIN ENTRY POINT
# ============================================================
if __name__ == "__main__":
    try:
        print(f"Loading master report from: {snakemake.input.master_report}")
        df = pd.read_parquet(snakemake.input.master_report)
        
        print("\n=== DIAGNOSTIC INFORMATION ===")
        print(f"Total rows: {len(df)}")
        print(f"Columns: {list(df.columns)}")
        
        if 'Gene_Name' in df.columns:
            print(f"\nGene_Name column exists")
            print(f"Non-null Gene_Name values: {df['Gene_Name'].notna().sum()}")
            print(f"Sample Gene_Name values: {df['Gene_Name'].dropna().head(10).tolist()}")
        else:
            print("\nWARNING: Gene_Name column DOES NOT EXIST")
        
        if 'Is_High_Confidence' in df.columns:
            print(f"\nHigh confidence detections: {(df['Is_High_Confidence'] == True).sum()}")
        else:
            print("\nWARNING: Is_High_Confidence column DOES NOT EXIST")
        
        df = _ensure_columns(df)
        print(f"\nAfter _ensure_columns:")
        print(f"AMR_Family unique values: {df['AMR_Family'].nunique()}")
        print(f"AMR_Isoform unique values: {df['AMR_Isoform'].nunique()}")
        print(f"Sample AMR_Isoform values: {df['AMR_Isoform'].value_counts().head(10).to_dict()}")
        print("=== END DIAGNOSTIC ===\n")
        
        print("Diagnosing 'Other' AMR Class...")
        diagnostic_csv = os.path.join(os.path.dirname(snakemake.output.class_dist), "other_amr_diagnostic.csv")
        diagnose_other_amr_class(df, diagnostic_csv)
        
        for out_path in [snakemake.output.heatmap, snakemake.output.class_dist, 
                         snakemake.output.factor_graph, snakemake.output.class_dist_log,
                         snakemake.output.heatmap_clean, snakemake.output.variants_table,
                         snakemake.output.isoform_heatmap_clean, snakemake.output.heatmap_per_sample,
                         snakemake.output.isoform_heatmap_per_sample]:
            os.makedirs(os.path.dirname(out_path), exist_ok=True)
        
        print("Generating AMR Family Heatmap...")
        plot_amr_heatmap(df, snakemake.output.heatmap)
        
        print("Generating AMR Class Distribution...")
        plot_class_distribution(df, snakemake.output.class_dist)
        
        print("Generating Local Factor Graph...")
        edges_by_sample = read_edges(snakemake.input.edges)
        posteriors_by_sample = read_reports(snakemake.input.reports)
        plot_local_factor_graph(df, edges_by_sample, posteriors_by_sample, snakemake.output.factor_graph)
        
        print("Generating Log-Scale AMR Class Distribution...")
        plot_class_distribution_log(df, snakemake.output.class_dist_log)
        
        print("Generating Clean AMR Family Heatmap...")
        plot_amr_heatmap_clean(df, snakemake.output.heatmap_clean)
        
        print("Generating AMR Variants Table...")
        generate_amr_variants_table(df, snakemake.output.variants_table)
        
        print("Generating Clean AMR Isoform Heatmap...")
        plot_amr_isoform_heatmap_clean(df, snakemake.output.isoform_heatmap_clean)
        
        print("Generating Per-Sample AMR Heatmap...")
        plot_amr_heatmap_per_sample(df, snakemake.output.heatmap_per_sample)
        
        print("Generating Per-Sample AMR Isoform Heatmap...")
        plot_amr_isoform_heatmap_per_sample(df, snakemake.output.isoform_heatmap_per_sample)
        
        print("Visualization completed successfully.")

    except Exception as e:
        print(f"ERROR: Visualization failed. {str(e)}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)