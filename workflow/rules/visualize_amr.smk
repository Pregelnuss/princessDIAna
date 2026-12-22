# Visualisations for the report
# TODO: separate general visualisations from the explicit dataset used for the thesis


import re

VIS = os.path.join(config["results_dir"], "visualizations")
AMR_VIS = config["amr_visualization"]
REPORTS_CFG = config.get("reports", {}) or {}
# Heatmaps with samples on the x-axis put them on the y-axis from this many samples on (if wider than tall)
VERTICAL_FROM = REPORTS_CFG.get("vertical_from_samples", 15)
# Extra sets of families with their own plots: {path name: (config name, family entries)}
FAMILY_SUBSETS = {re.sub(r"[^A-Za-z0-9]+", "_", str(k)).strip("_"): (str(k), v)
                  for k, v in (AMR_VIS.get("family_subsets") or {}).items()}
EDGES = expand(os.path.join(config["results_dir"], "inference/{sample}_edges.parquet"), sample=SAMPLES)
REPORTS = expand(os.path.join(config["results_dir"], "inference/{sample}_final_amr_report.parquet"), sample=SAMPLES)


# All AMR (CARD) proteins: gene families, best protein groups, drug classes, mechanisms, evidence
rule visualize_amr_results:
	input:
		master_report=os.path.join(config["results_dir"], "inference/master_amr_report.parquet"),
		edges=EDGES,
		reports=REPORTS,
		family_calls=FAMILY_CALLS
	output:
		heatmap_per_sample=os.path.join(VIS, "amr_heatmap_per_sample.png"),
		# CARD families split where CARD lists several ("Van ligase;glycopeptide resistance gene cluster")
		family_split_heatmap=os.path.join(VIS, "amr_family_split_heatmap.png"),
		# family calls and variants (amr_families.py), not read off one isoform
		family_calls_heatmap=os.path.join(VIS, "family_calls_heatmap.png"),
		isoform_heatmap_per_sample=os.path.join(VIS, "amr_isoform_heatmap_per_sample.png"),
		drug_class=os.path.join(VIS, "amr_drug_class.png"),
		mechanism=os.path.join(VIS, "amr_mechanism.png"),
		posterior_vs_peptides=os.path.join(VIS, "amr_posterior_vs_peptides.png"),
		factor_graph=os.path.join(VIS, "local_factor_graph.png"),
		detections_table=os.path.join(VIS, "amr_detections_per_sample.tsv")
	params:
		threshold=AMR_VIS["posterior_threshold"],
		vertical_from_samples=VERTICAL_FROM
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
		equivalent_residues=config["inference"]["equivalent_residues"],
		vertical_from_samples=VERTICAL_FROM
	log:
		os.path.join(config["results_dir"], "logs/visualizations/families_of_interest.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/visualize_families_of_interest.py"


# The same plots for each family subset (amr_visualization: family_subsets), e.g. only van and mecA
SUBSET_VIS = os.path.join(VIS, "subsets/{subset}")

rule visualize_family_subset:
	input:
		master_report=os.path.join(config["results_dir"], "inference/master_amr_report.parquet"),
		edges=EDGES,
		reports=REPORTS,
		card_fasta=os.path.join(config["results_dir"], "dbs/card/card_downloaded.fasta")
	output:
		posterior_heatmap=os.path.join(SUBSET_VIS, "posterior_heatmap.png"),
		isoform_heatmap=os.path.join(SUBSET_VIS, "isoform_heatmap.png"),
		peptide_evidence=os.path.join(SUBSET_VIS, "peptide_evidence.png"),
		resolution=os.path.join(SUBSET_VIS, "isoform_resolution.png"),
		abundance=os.path.join(SUBSET_VIS, "abundance.png"),
		detections=os.path.join(SUBSET_VIS, "detections.tsv"),
		factor_graphs=directory(os.path.join(SUBSET_VIS, "factor_graphs")),
		coverage=directory(os.path.join(SUBSET_VIS, "coverage"))
	wildcard_constraints:
		subset="|".join(map(re.escape, FAMILY_SUBSETS)) or "no_subsets"
	params:
		families=lambda wildcards: FAMILY_SUBSETS[wildcards.subset][1],
		set_label=lambda wildcards: FAMILY_SUBSETS[wildcards.subset][0] + " families",
		threshold=AMR_VIS["posterior_threshold"],
		max_isoforms=AMR_VIS["max_isoforms"],
		max_graph_proteins=AMR_VIS["max_graph_proteins"],
		equivalent_residues=config["inference"]["equivalent_residues"],
		vertical_from_samples=VERTICAL_FROM
	log:
		os.path.join(config["results_dir"], "logs/visualizations/family_subset_{subset}.log")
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
		families=config["evaluation"]["families"],
		family_settings=config["inference"]["family_calls"],
		crap_prefix=config["crap"]["prefix"],
		vertical_from_samples=VERTICAL_FROM
	log:
		os.path.join(config["results_dir"], "logs/evaluation/evaluate_vs_paper.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/evaluate_vs_paper.py"


# Performance against PCR/NGS over the prior x leak grid (both Noisy-OR methods). Not part of the report;
# run on its own: snakemake --use-conda -c 8 results/evaluation/grid_metrics.tsv
rule evaluate_grid:
	input:
		supplement=config["evaluation"]["paper_supplement"] or [],
		edges=EDGES,
		reports=REPORTS
	output:
		metrics=os.path.join(EVAL, "grid_metrics.tsv"),
		calls=os.path.join(EVAL, "grid_calls.tsv")
	params:
		threshold=AMR_VIS["posterior_threshold"],
		priors=AMR_VIS.get("sensitivity", {}).get("priors", [0.001, 0.01, 0.1]),
		leaks=AMR_VIS.get("sensitivity", {}).get("leak_probabilities", [0.0001, 0.001, 0.01]),
		inference=config["inference"],
		families=config["evaluation"]["families"],
		family_settings=config["inference"]["family_calls"],
		crap_prefix=config["crap"]["prefix"]
	log:
		os.path.join(config["results_dir"], "logs/evaluation/evaluate_grid.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/evaluate_grid.py"


# AMR family calls outside the study's PCR panel: acquired vs chromosomal, with an educated guess of their
# phenotypic relevance from the study's AST (table S7). Needs the supplement, so it runs with the evaluation.
NEW_CALLS = os.path.join(EVAL, "new_calls")

rule new_amr_calls:
	input:
		family_calls=FAMILY_CALLS,
		aro_index=os.path.join(config["results_dir"], "dbs/card/aro_index.tsv"),
		aro_obo=rules.download_card_annotation.output.obo,
		pathogens=rules.download_card_annotation.output.pathogens,
		supplement=config["evaluation"]["paper_supplement"] or []
	output:
		calls=os.path.join(NEW_CALLS, "new_calls.tsv"),
		by_drug=os.path.join(NEW_CALLS, "new_calls_by_drug.tsv"),
		summary=os.path.join(NEW_CALLS, "new_calls_summary.tsv"),
		families=os.path.join(NEW_CALLS, "new_calls_families.tsv"),
		png=os.path.join(NEW_CALLS, "new_calls.png")
	params:
		families=config["evaluation"]["families"]
	log:
		os.path.join(config["results_dir"], "logs/evaluation/new_amr_calls.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/new_amr_calls.py"


# AMR report: all AMR visualisations with a short description in one self-contained HTML file, plus the
# targeted databases and settings (sections: config reports: amr). The evaluation is included when
# evaluation: paper_supplement is set. Aim 1 has its own report (species_id_report in species_id.smk).
AIM1_RAN = not USE_METADATA_FOR_AIM2
AMR_REPORT = os.path.join(VIS, "amr_report.html")
AMR_REPORT_SECTIONS = os.path.join(VIS, "report_parts/amr.json")
FINAL_REPORT = os.path.join(VIS, "final_report.html")


def subset_outputs():
	out = {}
	for name in FAMILY_SUBSETS:
		for key in ["posterior_heatmap", "isoform_heatmap", "peptide_evidence", "resolution", "abundance", "detections"]:
			path = getattr(rules.visualize_family_subset.output, key)
			out[f"subset_{name}_{key}"] = path.replace("{subset}", name)
	return out


def targeted_dbs(wildcards):
	"""The targeted database of every species, known once the TaxIDs are (checkpoint)."""
	return sorted({os.path.join(config["results_dir"], f"dbs/consolidated_{get_taxid(s)}.fasta") for s in SAMPLES})


rule report_visualizations:
	input:
		**rules.visualize_amr_results.output,
		**{k: v for k, v in rules.visualize_families_of_interest.output.items() if k != "detections"},
		foi_detections=rules.visualize_families_of_interest.output.detections,
		sensitivity=rules.foi_sensitivity.output.png,
		sensitivity_tsv=rules.foi_sensitivity.output.tsv,
		sample_summary=os.path.join(config["results_dir"], "inference/sample_level_summary.tsv"),
		sample_species=SAMPLE_SPECIES,
		family_calls_table=FAMILY_CALLS,
		graph_overview=rules.visualize_graph.output.overview,
		graph_stats=rules.visualize_graph.output.stats,
		bp_convergence=rules.visualize_graph.output.convergence,
		targeted_dbs=targeted_dbs,
		**({f"eval_{k}": v for k, v in rules.evaluate_vs_paper.output.items()} if EVALUATE else {}),
		**({f"new_{k}": v for k, v in rules.new_amr_calls.output.items()} if EVALUATE else {}),
		**subset_outputs()
	output:
		html=AMR_REPORT,
		sections=AMR_REPORT_SECTIONS
	params:
		toggles=REPORTS_CFG.get("amr", {}),
		families=AMR_VIS["families_of_interest"],
		subsets={name: entries for name, entries in FAMILY_SUBSETS.values()},
		threshold=AMR_VIS["posterior_threshold"],
		inference=config["inference"],
		diann=config["diann"],
		card=config["card"],
		crap=config["crap"],
		crap_prefix=config["crap"]["prefix"],
		max_reference_proteomes=config["species_id"]["max_reference_proteomes"]
	log:
		os.path.join(config["results_dir"], "logs/visualizations/report.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/report_visualizations.py"


# Final report: the Aim 1 report (when Aim 1 ran) and the AMR report in one HTML file
rule final_report:
	input:
		amr=AMR_REPORT_SECTIONS,
		**({"species_id": SPECIES_REPORT_SECTIONS} if AIM1_RAN else {})
	output:
		html=FINAL_REPORT
	log:
		os.path.join(config["results_dir"], "logs/visualizations/final_report.log")
	conda:
		"../envs/visualization.yaml"
	script:
		"../scripts/report_final.py"
