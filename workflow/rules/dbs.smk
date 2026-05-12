ESKAPE_KEYS = list(config["eskape_species"].keys())

# UniProt DB
rule download_uniprot:
	output:
		fasta = os.path.join(config["results_dir"], "dbs/eskape/{species_key}.fasta")
	params:
		taxid = lambda wildcards: config["eskape_species"][wildcards.species_key],
		url = lambda wildcards: (
			f"{config['uniprot']['base_url']}"
			f"{config['uniprot']['stream_endpoint']}?"
			f"format={config['eskape_species'][wildcards.species_key]})"
			f"query=(organism_id:{config['eskape_species'][wildcards.species_key]})"
			f" AND (reviewed:true)"),
		retries = config["uniprot"]["max_retries"],
		retry_delay = config["uniprot"]["retry_delay"],
		timeout = config["uniprot"]["timeout"]
	log: "logs/download_uniprot/{species_key}.log"
	shell:
		"""
		set -euo pipefail
		mkdir -p $(dirname {output.fasta}) $(dirname {log})

		echo "Downloading proteome for TaxID {params.taxid} ({wildcards.species_key})..." >&2

		
		curl -L -f --connect-timeout 30 --max-time {params.timeout} \
             		--retry {params.retries} --retry-delay {params.retry_delay} \
             		--retry-all-errors \
             		"{params.url}" \
             		-o {output.fasta} 2>> {log}
		
		if [ ! -s {output.fasta} ]; then
            		echo "ERROR: Download failed or empty for {wildcards.species_key}" >&2
            		cat {log} >&2
            		exit 1
        	fi

		HEADER_COUNT=$(grep -c '^>' {output.fasta} || echo 0)
        	echo "Downloaded {wildcards.species_key}: $HEADER_COUNT reviewed proteins" >> {log}
        	"""

### cRAP DB
rule download_crap:
    output:
        fasta = os.path.join(config["results_dir"], "dbs/crap/crap.fasta")
    log:
        "logs/crap_download.log"
    params:
        url = config["crap"]["url"]
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {log})
        
        curl -L -f --connect-timeout 30 --max-time 300 --retry 3 \
             "{params.url}" -o {output.fasta} 2>> {log}
        
        COUNT=$(grep -c '^>' {output.fasta})
        echo "cRAP database downloaded: $COUNT contaminant sequences" > {log}
        """

### CARD DB
rule download_card:
    output:
        fasta = os.path.join(config["results_dir"], "dbs/card/card.fasta")
    log:
        "logs/card_download.log"
    params:
        url = "https://card.mcmaster.ca/latest/data",
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {log})
               
        # Download main database (CARD provides compressed TAR)
        curl -L -f --connect-timeout 30 --max-time 600 --retry 3 \
             "{params.url}" -o card_data.tar.gz 2>> {log}
        
        # Extract FASTA (CARD structure: card_data/protein_fasta_proteome.fasta)
        tar -xzf card_data.tar.gz
        find card_data -name "*.fasta" -exec mv {{}} {output.fasta} \;
        
        # Cleanup
        rm -rf card_data card_data.tar.gz
        
        echo "CARD database downloaded" > {log}
        """

### complete DB (all DBs concatenated)
rule build_complete_db:
    input:
        eskape = expand(os.path.join(config["results_dir"], "dbs/eskape/{key}.fasta"), key=ESKAPE_KEYS),
        card = os.path.join(config["results_dir"], "dbs/card/card.fasta"),
        crap = os.path.join(config["results_dir"], "dbs/crap/crap.fasta")
    output:
        db = os.path.join(config["results_dir"], "dbs/final/final_db.fasta"),
        stats = os.path.join(config["results_dir"], "dbs/final/final_db_stats.tsv")
    shell:
        r"""
        set -euo pipefail

        # Concatenate all databases
        cat {input.eskape} {input.card} {input.crap} > {output.db}

        # Generate stats - reference each input explicitly (no bash variable interpolation)
        echo -e "source\tprotein_count" > {output.stats}
        
        # ESKAPE: sum counts across all species files
        eskape_count=0
        for f in {input.eskape}; do
            eskape_count=$((eskape_count + $(grep -c '^>' "$f")))
        done
        echo -e "eskape\t$eskape_count" >> {output.stats}
        
        # CARD
        card_count=$(grep -c '^>' {input.card})
        echo -e "card\t$card_count" >> {output.stats}
        
        # cRAP
        crap_count=$(grep -c '^>' {input.crap})
        echo -e "crap\t$crap_count" >> {output.stats}

        TOTAL=$(grep -c '^>' {output.db})
        echo "Complete search DB: $TOTAL proteins" >&2
        """
