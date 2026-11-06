VIS = os.path.join(config["results_dir"], "visualizations")
AMR_VIS = config["amr_visualization"]


rule visualize_amr_results:
	input:
		master_report=os.path.join(config["results_dir"], "inference/master_amr_report.parquet"),
		# per-sample graphs and posteriors for the local factor graph
		edges=expand(os.path.join(config["results_dir"], "inference/{sample}_edges.parquet"), sample=SAMPLES),
		reports=expand(os.path.join(config["results_dir"], "inference/{sample}_final_amr_report.parquet"), sample=SAMPLES)
	output:
		heatmap=os.path.join(VIS, "amr_family_heatmap.png"),
		class_dist=os.path.join(VIS, "amr_class_distribution.png"),
		factor_graph=os.path.join(VIS, "local_factor_graph.png"),
		class_dist_log=os.path.join(VIS, "amr_class_distribution_log.png"),
		heatmap_clean=os.path.join(VIS, "amr_family_heatmap_clean.png"),
		variants_table=os.path.join(VIS, "amr_variants_per_species.csv"),
		isoform_heatmap_clean=os.path.join(VIS, "amr_isoform_heatmap_clean.png"),
		heatmap_per_sample=os.path.join(VIS, "amr_heatmap_per_sample.png"),
		isoform_heatmap_per_sample=os.path.join(VIS, "amr_isoform_heatmap_per_sample.png")
	log:
		os.path.join(config["results_dir"], "logs/visualizations/visualize_amr.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/visualize_amr_results.py"


# Only the AMR gene families of interest from the config
rule visualize_families_of_interest:
	input:
		master_report=os.path.join(config["results_dir"], "inference/master_amr_report.parquet"),
		edges=expand(os.path.join(config["results_dir"], "inference/{sample}_edges.parquet"), sample=SAMPLES),
		reports=expand(os.path.join(config["results_dir"], "inference/{sample}_final_amr_report.parquet"), sample=SAMPLES)
	output:
		posterior_heatmap=os.path.join(VIS, "foi_posterior_heatmap.png"),
		isoform_heatmap=os.path.join(VIS, "foi_isoform_heatmap.png"),
		peptide_evidence=os.path.join(VIS, "foi_peptide_evidence.png"),
		detections=os.path.join(VIS, "foi_detections.tsv"),
		factor_graphs=directory(os.path.join(VIS, "foi_factor_graphs"))
	params:
		families=AMR_VIS["families_of_interest"],
		threshold=AMR_VIS["posterior_threshold"],
		max_isoforms=AMR_VIS["max_isoforms"],
		max_graph_proteins=AMR_VIS["max_graph_proteins"]
	log:
		os.path.join(config["results_dir"], "logs/visualizations/families_of_interest.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/visualize_families_of_interest.py"


# Size, ambiguity and components of the peptide-protein graphs, posteriors per protein source
rule visualize_graph:
	input:
		edges=expand(os.path.join(config["results_dir"], "inference/{sample}_edges.parquet"), sample=SAMPLES),
		reports=expand(os.path.join(config["results_dir"], "inference/{sample}_final_amr_report.parquet"), sample=SAMPLES)
	output:
		overview=os.path.join(VIS, "graph_overview.png"),
		stats=os.path.join(VIS, "graph_stats.tsv")
	params:
		threshold=AMR_VIS["posterior_threshold"]
	log:
		os.path.join(config["results_dir"], "logs/visualizations/graph.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/visualize_graph.py"


# Comparison with the PCR/NGS truth and the MS results of the original study
EVAL = os.path.join(config["results_dir"], "evaluation")
EVALUATE = bool(config["evaluation"]["paper_supplement"])

rule evaluate_vs_paper:
	input:
		supplement=config["evaluation"]["paper_supplement"] or [],
		metadata=METADATA_FILE,
		edges=expand(os.path.join(config["results_dir"], "inference/{sample}_edges.parquet"), sample=SAMPLES),
		reports=expand(os.path.join(config["results_dir"], "inference/{sample}_final_amr_report.parquet"), sample=SAMPLES)
	output:
		family_calls=os.path.join(EVAL, "family_calls.tsv"),
		variant_calls=os.path.join(EVAL, "variant_calls.tsv"),
		metrics=os.path.join(EVAL, "metrics.tsv"),
		family_matrix=os.path.join(EVAL, "eval_family_matrix.png"),
		performance=os.path.join(EVAL, "eval_performance.png"),
		threshold=os.path.join(EVAL, "eval_threshold.png"),
		posteriors=os.path.join(EVAL, "eval_posteriors.png")
	params:
		threshold=AMR_VIS["posterior_threshold"],
		min_family_peptides=config["evaluation"]["min_family_peptides"],
		families=config["evaluation"]["families"]
	log:
		os.path.join(config["results_dir"], "logs/evaluation/evaluate_vs_paper.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/evaluate_vs_paper.py"


# All visualisations with a short description in one self-contained HTML file
rule report_visualizations:
	input:
		**rules.visualize_amr_results.output,
		**{k: v for k, v in rules.visualize_families_of_interest.output.items() if k != "detections"},
		foi_detections=rules.visualize_families_of_interest.output.detections,
		sample_summary=os.path.join(config["results_dir"], "inference/sample_level_summary.tsv"),
		graph_overview=rules.visualize_graph.output.overview,
		graph_stats=rules.visualize_graph.output.stats,
		**({f"eval_{k}": v for k, v in rules.evaluate_vs_paper.output.items()} if EVALUATE else {})
	output:
		html=os.path.join(VIS, "amr_report.html")
	params:
		families=AMR_VIS["families_of_interest"],
		threshold=AMR_VIS["posterior_threshold"]
	log:
		os.path.join(config["results_dir"], "logs/visualizations/report.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/report_visualizations.py"
