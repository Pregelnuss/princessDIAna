import os
import pandas as pd

# 1. Define the definitive list of samples from metadata at parse time
_metadata_df = pd.read_csv("resources/metadata/sample_metadata.tsv", sep="\t")
_metadata_df.columns = [c.strip().lower() for c in _metadata_df.columns]
_sample_col = next((c for c in _metadata_df.columns if c in ["sample_id", "sample", "sampleid"]), None)
ALL_SAMPLES = _metadata_df[_sample_col].astype(str).str.strip().str.replace(r"\.(raw|mzML)$", "", regex=True).tolist()

def get_sample_to_taxid_map():
    """Reads validated_metadata.tsv (or fallback) to build {sample: taxid} dictionary."""
    tsv_path = os.path.join(config["results_dir"], "metadata/validated_metadata.tsv")
    
    if not os.path.exists(tsv_path):
        tsv_path = "resources/metadata/sample_metadata.tsv"
        
    if os.path.exists(tsv_path):
        df = pd.read_csv(tsv_path, sep="\t")
        df.columns = [c.strip().lower() for c in df.columns]
        
        sample_col = next((c for c in df.columns if c in ["sample_id", "sample", "sampleid"]), None)
        taxid_col = next((c for c in df.columns if c in ["confirmed_taxid", "taxid", "tax_id"]), None)

        if sample_col and taxid_col:
            samples = df[sample_col].astype(str).str.strip().str.replace(r"\.(raw|mzML)$", "", regex=True)
            taxids = df[taxid_col].astype(str).str.strip()
            return dict(zip(samples, taxids))
            
    return {}

def get_fasta_for_sample(wildcards):
    """Input function mapping wildcards.sample to its specific consolidated FASTA file."""
    sample_taxid_map = get_sample_to_taxid_map()
    taxid = sample_taxid_map.get(str(wildcards.sample))
    
    if not taxid:
        raise ValueError(
            f"No TaxID found for sample '{wildcards.sample}' in metadata. "
            f"Parsed samples in map: {list(sample_taxid_map.keys())}"
        )
        
    return os.path.join(config["results_dir"], f"dbs/consolidated_{taxid}.fasta")


rule build_bipartite_graph:
    input:
        report=os.path.join(config["results_dir"], "diann/{sample}_report.parquet"),
        fasta=get_fasta_for_sample
    output:
        edges=os.path.join(config["results_dir"], "inference/{sample}_edges.parquet")
    log:
        os.path.join(config["results_dir"], "logs/inference/build_graph_{sample}.log")
    benchmark:
        os.path.join(config["results_dir"], "benchmarks/inference/build_graph_{sample}.tsv")
    conda:
        "../envs/inference.yaml"
    threads: 1
    script:
        "../scripts/build_bipartite_graph.py"


rule run_noisy_or_inference:
    input:
        edges=os.path.join(config["results_dir"], "inference/{sample}_edges.parquet")
    output:
        posteriors=os.path.join(config["results_dir"], "inference/{sample}_noisy_or_posteriors.parquet"),
        convergence=os.path.join(config["results_dir"], "inference/{sample}_noisy_or_convergence.tsv")
    log:
        os.path.join(config["results_dir"], "logs/inference/noisy_or_{sample}.log")
    benchmark:
        os.path.join(config["results_dir"], "benchmarks/inference/noisy_or_{sample}.tsv")
    conda:
        "../envs/inference.yaml"
    threads: 1
    params:
        max_iterations=100,
        tolerance=1e-4,
        leak_probability=0.001,
        inhibition_probability=0.1
    script:
        "../scripts/run_noisy_or_inference.py"


rule generate_final_amr_report:
    input:
        posteriors=os.path.join(config["results_dir"], "inference/{sample}_noisy_or_posteriors.parquet"),
        edges=os.path.join(config["results_dir"], "inference/{sample}_edges.parquet"),
        diann_report=os.path.join(config["results_dir"], "diann/{sample}_report.parquet"),
        fasta=get_fasta_for_sample,
        card_db="resources/dbs/card_proteins.fasta"
    output:
        final_report=os.path.join(config["results_dir"], "inference/{sample}_final_amr_report.parquet"),
        summary=os.path.join(config["results_dir"], "inference/{sample}_amr_summary.tsv")
    log:
        os.path.join(config["results_dir"], "logs/inference/final_report_{sample}.log")
    benchmark:
        os.path.join(config["results_dir"], "benchmarks/inference/final_report_{sample}.tsv")
    conda:
        "../envs/inference.yaml"
    threads: 1
    script:
        "../scripts/generate_final_amr_report.py"


# 2. Use expand() with the static ALL_SAMPLES list instead of glob
rule aggregate_all_samples_report:
    input:
        reports=expand(os.path.join(config["results_dir"], "inference/{sample}_final_amr_report.parquet"), sample=ALL_SAMPLES),
        metadata="resources/metadata/sample_metadata.tsv"
    output:
        master_report=os.path.join(config["results_dir"], "inference/master_amr_report.parquet"),
        master_tsv=os.path.join(config["results_dir"], "inference/master_amr_report.tsv"),
        sample_summary=os.path.join(config["results_dir"], "inference/sample_level_summary.tsv")
    log:
        os.path.join(config["results_dir"], "logs/inference/aggregate_all_samples.log")
    conda:
        "../envs/inference.yaml"
    script:
        "../scripts/aggregate_all_samples.py"


rule generate_master_summary:
    input:
        master_report=os.path.join(config["results_dir"], "inference/master_amr_report.parquet")
    output:
        summary_report=os.path.join(config["results_dir"], "inference/master_summary_report.txt"),
        amr_class_distribution=os.path.join(config["results_dir"], "inference/amr_class_distribution.tsv"),
        top_amr_genes=os.path.join(config["results_dir"], "inference/top_amr_genes.tsv"),
        species_summary=os.path.join(config["results_dir"], "inference/species_amr_summary.tsv"),
        high_confidence_amr=os.path.join(config["results_dir"], "inference/high_confidence_amr.tsv")
    log:
        os.path.join(config["results_dir"], "logs/inference/master_summary.log")
    conda:
        "../envs/inference.yaml"
    script:
        "../scripts/generate_master_summary.py"