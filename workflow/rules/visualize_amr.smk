VIS = os.path.join(config["results_dir"], "visualizations")
AMR_VIS = config["amr_visualization"]
EDGES = expand(os.path.join(config["results_dir"], "inference/{sample}_edges.parquet"), sample=SAMPLES)
REPORTS = expand(os.path.join(config["results_dir"], "inference/{sample}_final_amr_report.parquet"), sample=SAMPLES)


# All AMR (CARD) proteins: gene families, best protein groups, drug classes, mechanisms, evidence
rule visualize_amr_results:
	input:
		master_report=os.path.join(config["results_dir"], "inference/master_amr_report.parquet"),
		edges=EDGES,
		reports=REPORTS
	output:
		heatmap_per_sample=os.path.join(VIS, "amr_heatmap_per_sample.png"),
		isoform_heatmap_per_sample=os.path.join(VIS, "amr_isoform_heatmap_per_sample.png"),
		drug_class=os.path.join(VIS, "amr_drug_class.png"),
		mechanism=os.path.join(VIS, "amr_mechanism.png"),
		posterior_vs_peptides=os.path.join(VIS, "amr_posterior_vs_peptides.png"),
		factor_graph=os.path.join(VIS, "local_factor_graph.png"),
		detections_table=os.path.join(VIS, "amr_detections_per_sample.tsv")
	params:
		threshold=AMR_VIS["posterior_threshold"]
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
		edges=EDGES,
		reports=REPORTS,
		card_fasta=os.path.join(config["results_dir"], "dbs/card/card_downloaded.fasta")
	output:
		posterior_heatmap=os.path.join(VIS, "foi_posterior_heatmap.png"),
		isoform_heatmap=os.path.join(VIS, "foi_isoform_heatmap.png"),
		peptide_evidence=os.path.join(VIS, "foi_peptide_evidence.png"),
		resolution=os.path.join(VIS, "foi_isoform_resolution.png"),
		abundance=os.path.join(VIS, "foi_abundance.png"),
		detections=os.path.join(VIS, "foi_detections.tsv"),
		factor_graphs=directory(os.path.join(VIS, "foi_factor_graphs")),
		coverage=directory(os.path.join(VIS, "foi_coverage"))
	params:
		families=AMR_VIS["families_of_interest"],
		threshold=AMR_VIS["posterior_threshold"],
		max_isoforms=AMR_VIS["max_isoforms"],
		max_graph_proteins=AMR_VIS["max_graph_proteins"],
		equivalent_residues=config["inference"]["equivalent_residues"]
	log:
		os.path.join(config["results_dir"], "logs/visualizations/families_of_interest.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/visualize_families_of_interest.py"


# Posteriors of the families of interest over a grid of Noisy-OR prior and leak probability
rule foi_sensitivity:
	input:
		edges=EDGES,
		reports=REPORTS
	output:
		png=os.path.join(VIS, "foi_sensitivity.png"),
		tsv=os.path.join(VIS, "foi_sensitivity.tsv")
	params:
		families=AMR_VIS["families_of_interest"],
		threshold=AMR_VIS["posterior_threshold"],
		priors=AMR_VIS.get("sensitivity", {}).get("priors", [0.001, 0.01, 0.1]),
		leaks=AMR_VIS.get("sensitivity", {}).get("leak_probabilities", [0.0001, 0.001, 0.01]),
		inference=config["inference"]
	log:
		os.path.join(config["results_dir"], "logs/visualizations/foi_sensitivity.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/foi_sensitivity.py"


# Size, ambiguity and components of the peptide-protein graphs, posteriors per protein source, BP convergence
rule visualize_graph:
	input:
		edges=EDGES,
		reports=REPORTS,
		convergence=expand(os.path.join(config["results_dir"], "inference/{sample}_noisy_or_convergence.tsv"), sample=SAMPLES)
	output:
		overview=os.path.join(VIS, "graph_overview.png"),
		stats=os.path.join(VIS, "graph_stats.tsv"),
		convergence=os.path.join(VIS, "bp_convergence.png")
	params:
		threshold=AMR_VIS["posterior_threshold"],
		tolerance=config["inference"]["tolerance"]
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
		species=SAMPLE_SPECIES,
		edges=EDGES,
		reports=REPORTS
	output:
		family_calls=os.path.join(EVAL, "family_calls.tsv"),
		variant_calls=os.path.join(EVAL, "variant_calls.tsv"),
		metrics=os.path.join(EVAL, "metrics.tsv"),
		family_matrix=os.path.join(EVAL, "eval_family_matrix.png"),
		performance=os.path.join(EVAL, "eval_performance.png"),
		threshold=os.path.join(EVAL, "eval_threshold.png"),
		posteriors=os.path.join(EVAL, "eval_posteriors.png"),
		variant_resolution=os.path.join(EVAL, "eval_variant_resolution.png"),
		upset=os.path.join(EVAL, "eval_upset.png"),
		posterior_vs_peptides=os.path.join(EVAL, "eval_posterior_vs_peptides.png")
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


# All visualisations with a short description in one self-contained HTML file. Aim 1 plots are included
# when Aim 1 ran (metadata: use_for_aim2: false), the evaluation when evaluation: paper_supplement is set.
AIM1_RAN = not USE_METADATA_FOR_AIM2

rule report_visualizations:
	input:
		**rules.visualize_amr_results.output,
		**{k: v for k, v in rules.visualize_families_of_interest.output.items() if k != "detections"},
		foi_detections=rules.visualize_families_of_interest.output.detections,
		sensitivity=rules.foi_sensitivity.output.png,
		sensitivity_tsv=rules.foi_sensitivity.output.tsv,
		sample_summary=os.path.join(config["results_dir"], "inference/sample_level_summary.tsv"),
		sample_species=SAMPLE_SPECIES,
		graph_overview=rules.visualize_graph.output.overview,
		graph_stats=rules.visualize_graph.output.stats,
		bp_convergence=rules.visualize_graph.output.convergence,
		**({f"eval_{k}": v for k, v in rules.evaluate_vs_paper.output.items()} if EVALUATE else {}),
		**({f"species_{k}": v for k, v in SPECIES_PLOTS.items()} if AIM1_RAN else {})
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
