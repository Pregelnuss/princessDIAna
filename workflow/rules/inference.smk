import os
import pandas as pd

# Samples (SAMPLES) and the per-sample FASTA (get_fasta_for_sample) come from common.smk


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
    params:
        equivalent_residues=config["inference"]["equivalent_residues"]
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
        max_iterations=config["inference"]["max_iterations"],
        tolerance=config["inference"]["tolerance"],
        leak_probability=config["inference"]["leak_probability"],
        inhibition_probability=config["inference"]["inhibition_probability"],
        prior=config["inference"]["prior"],
        damping=config["inference"]["damping"],
        group_indistinguishable=config["inference"]["group_indistinguishable"]
    script:
        # "bp": loopy belief propagation with cavity messages, "legacy": the first implementation
        "../scripts/run_noisy_or_bp.py" if config["inference"]["noisy_or"] == "bp" else "../scripts/run_noisy_or_inference.py"


rule generate_final_amr_report:
    input:
        posteriors=os.path.join(config["results_dir"], "inference/{sample}_noisy_or_posteriors.parquet"),
        edges=os.path.join(config["results_dir"], "inference/{sample}_edges.parquet"),
        diann_report=os.path.join(config["results_dir"], "diann/{sample}_report.parquet"),
        fasta=get_fasta_for_sample,
        card_db=os.path.join(config["results_dir"], "dbs/card/card_downloaded.fasta"),
        aro_index=os.path.join(config["results_dir"], "dbs/card/aro_index.tsv")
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


rule aggregate_all_samples_report:
    input:
        reports=expand(os.path.join(config["results_dir"], "inference/{sample}_final_amr_report.parquet"), sample=SAMPLES),
        metadata=METADATA_FILE
    output:
        master_report=os.path.join(config["results_dir"], "inference/master_amr_report.parquet"),
        master_tsv=os.path.join(config["results_dir"], "inference/master_amr_report.tsv"),
        sample_summary=os.path.join(config["results_dir"], "inference/sample_level_summary.tsv")
    params:
        threshold=config["amr_visualization"]["posterior_threshold"]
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
    params:
        threshold=config["amr_visualization"]["posterior_threshold"]
    log:
        os.path.join(config["results_dir"], "logs/inference/master_summary.log")
    conda:
        "../envs/inference.yaml"
    script:
        "../scripts/generate_master_summary.py"