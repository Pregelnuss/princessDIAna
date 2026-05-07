rule uniprotreviewed:
	output:
		fasta = os.path.join(config["results_dir"], "dbs/eskape/{species_key}.fasta")
	params:
		taxid = lambda wildcards: config["eskape_species"],[wildcards.species_key],
		
