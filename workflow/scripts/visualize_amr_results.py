import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import networkx as nx
import os
import sys
import re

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
    
    if 'Gene_Name' in df.columns:
        df['AMR_Family'] = df['Gene_Name'].apply(_extract_amr_family)
        df['AMR_Isoform'] = df['Gene_Name'].apply(_extract_amr_isoform)
    else:
        df['AMR_Family'] = 'Unknown'
        df['AMR_Isoform'] = 'Unknown'
    
    if 'AMR_Class' not in df.columns:
        df['AMR_Class'] = df['AMR_Family']
    
    # --- RECODE "OTHER" TO BIOLOGICAL CATEGORIES ---
    other_mask = df['AMR_Class'].astype(str).str.strip().str.lower() == 'other'
    if other_mask.any():
        intrinsic_mapping = {
            'OMPA': 'Porin', 'KPNE': 'Porin', 'LPTD': 'Membrane Transport',
            'TOLC': 'Efflux Pump', 'MSBA': 'Efflux Pump', 'EFRB': 'Efflux Pump',
            'H': 'Regulator', 'CPXA': 'Regulator', 'EMRR': 'Regulator',
            'RPOB': 'Target Modification'
        }
        df.loc[other_mask, 'AMR_Class'] = (
            df.loc[other_mask, 'AMR_Family']
            .map(intrinsic_mapping)
            .fillna('Other/Uncharacterized')
        )
    # -----------------------------------------------------
    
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

def plot_local_factor_graph(df, output_path):
    """Visualizes peptide sharing for an ambiguous AMR protein."""
    df = _ensure_columns(df)
    
    df['Total_Peptides'] = pd.to_numeric(df['Total_Peptides'], errors='coerce').fillna(0)
    df['Proteotypic_Peptides'] = pd.to_numeric(df['Proteotypic_Peptides'], errors='coerce').fillna(0)

    candidates = df[
        (df['Is_AMR_Candidate'] == True) & 
        (df['Total_Peptides'] > 1) & 
        (df['Proteotypic_Peptides'] < df['Total_Peptides'])
    ].sort_values('Total_Peptides', ascending=False)
    
    if candidates.empty:
        candidates = df[df['Is_AMR_Candidate'] == True].head(1)
        
    if candidates.empty:
        _create_placeholder(output_path, "No AMR candidates for factor graph.")
        return

    target_row = candidates.iloc[0]
    target_protein = str(target_row['Protein_ID'])
    target_gene = str(target_row.get('Gene_Name', 'Unknown_Gene'))
    
    G = nx.Graph()
    prob = target_row.get('Posterior_Probability', 0.0)
    G.add_node(target_protein, node_type='protein', color='red', 
               label=f"{target_gene}\n(P={prob:.2f})")
    
    peptides = str(target_row.get('Peptide_Sequences', '')).split(';')[:5]
    proteotypic_count = int(target_row.get('Proteotypic_Peptides', 0))
    
    for i, pep in enumerate(peptides):
        if not pep:
            continue
        pep_node = f"Pep_{i+1}"
        G.add_node(pep_node, node_type='peptide', color='lightblue', 
                   label=pep[:12] + "..." if len(pep) > 12 else pep)
        G.add_edge(target_protein, pep_node)
        
        if i >= proteotypic_count:
            comp_protein = f"Homolog_{i}"
            G.add_node(comp_protein, node_type='protein', color='orange', label="Homolog\n(Ambiguous)")
            G.add_edge(comp_protein, pep_node)

    pos = nx.spring_layout(G, k=0.8, seed=42)
    colors = [G.nodes[n]['color'] for n in G.nodes()]
    labels = {n: G.nodes[n]['label'] for n in G.nodes()}
    
    plt.figure(figsize=(10, 8))
    nx.draw(G, pos, node_color=colors, labels=labels, with_labels=True, 
            node_size=3500, font_size=9, font_weight='bold', edge_color='gray')
    plt.title(f'Local Factor Graph: {target_gene} ({target_protein})\nRed = Target, Orange = Homologs, Blue = Peptides', fontsize=12)
    plt.tight_layout()
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()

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
        plot_local_factor_graph(df, snakemake.output.factor_graph)
        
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