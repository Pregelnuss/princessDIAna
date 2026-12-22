# princessDIAna
BRANCHES:
- thesis (all tools, adapted to the evaluated dataset used, some legacy code)
- dev (work in progress, will be merged into main after the code is separated from the dataset completely and can be used fully for .d data as well)
- main (should work and not break for no reason)


Prerequisites: 
1) Snakemake installed in a fresh Conda environment.

Change the config only.

Dry run with: snakemake --use-conda -c 8 -n
Run with: snakemake --use-conda -c 8 

Help with installation:
1) Snakemake
2) getting the raw data, for this project run with bash: 
curl -s https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/03/PXD056051/   | grep -oP 'href="\K[^"]+\.raw(?=")'   | head -n 5   | while read -r file; do       aria2c -x 16 -s 16 --max-tries=50 "https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/03/PXD056051/$file";     done


Download MSFragger via https://msfragger-upgrader.nesvilab.org/upgrader/
and place it in /resources/msfragger.
Set tools: msfragger_jar in the config to the .jar (Java, Philosopher and DIA-Umpire are installed by the pipeline).

Species identification (Aim 1) only: snakemake --use-conda -c 8 species_id
Results: results/species_id/summary.tsv (one row per sample and method, compared with the metadata if given)
and results/species_id/{method}/{sample}/taxa.tsv (all taxa found in a sample).

AMR inference and visualisations (Aims 2 + 3) only: snakemake --use-conda -c 8 amr_report
Results: results/visualizations/amr_report.html (all plots with a short description, self-contained),
results/visualizations/foi_* (only the gene families of interest, set in config: amr_visualization: families_of_interest)
and results/inference/master_amr_report.tsv (all AMR proteins of all samples with their posterior).

HPC (SLURM): see docs/HPC.md, flowchart of all rules and files in docs/pipeline_flowchart.svg.
Targets per aim: aim1 (species identification), aim2 (DIA-NN + Noisy-OR), aim3 (evaluation, plots, HTML report).
