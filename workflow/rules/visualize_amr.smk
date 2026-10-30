rule visualize_amr_results:
	input:
		master_report=os.path.join(config["results_dir"], "inference/master_amr_report.parquet")
	output:
		heatmap=os.path.join(config["results_dir"], "visualizations/amr_family_heatmap.png"),
		class_dist=os.path.join(config["results_dir"], "visualizations/amr_class_distribution.png"),
		factor_graph=os.path.join(config["results_dir"], "visualizations/local_factor_graph.png"),
		class_dist_log=os.path.join(config["results_dir"], "visualizations/amr_class_distribution_log.png"),
		heatmap_clean=os.path.join(config["results_dir"], "visualizations/amr_family_heatmap_clean.png"),
		variants_table=os.path.join(config["results_dir"], "visualizations/amr_variants_per_species.csv"),
		isoform_heatmap_clean=os.path.join(config["results_dir"], "visualizations/amr_isoform_heatmap_clean.png"),
		heatmap_per_sample=os.path.join(config["results_dir"], "visualizations/amr_heatmap_per_sample.png"),
		isoform_heatmap_per_sample=os.path.join(config["results_dir"], "visualizations/amr_isoform_heatmap_per_sample.png")
	log:
		os.path.join(config["results_dir"], "logs/visualizations/visualize_amr.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/visualize_amr_results.py"