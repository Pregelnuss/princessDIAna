import os

# Is the final database provided by the user or should it be downloaded?
def get_final_database(wildcards):
    # Check if the file is in resources/dbs/ as stated in the config
    if os.path.exists(config["user_final_db"]):
        return config["user_final_db"]
    # If missing, go to the pipeline's automated build output so that all rules to download will be run
    return os.path.join(config["results_dir"], "dbs/final/automated_final_db.fasta")

# Automated download of all databases and concatenation:
# UniProt
rule download_uniprot:
    output:
        os.path.join(config["results_dir"], "dbs/eskape/{species_key}_downloaded.fasta")
    log:
        "logs/download_uniprot/{species_key}.log"
    params:
        base_url=config["uniprot"]["base_url"],
        endpoint=config["uniprot"]["stream_endpoint"],
        taxid=lambda wildcards: config["eskape_species"][wildcards.species_key],
        query_filter="%20AND%20(reviewed:true)" if config["uniprot"]["reviewed_only"] else ""
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname '{output}')" "$(dirname '{log}')"
        
        URL="{params.base_url}{params.endpoint}?format=fasta&query=(organism_id:{params.taxid}){params.query_filter}"
        
        curl -L -f --connect-timeout 30 --max-time 600 --retry 3 \
            "$URL" -o "{output}" 2> "{log}"
            
        if [ ! -s "{output}" ]; then
            echo "ERROR: Download failed or file empty for {wildcards.species_key}" >&2
            exit 1
        fi
        """
# bash strict mode, -f: hard failure if 404/500 error, -s: if file exists and size>0

# cRAP
rule process_crap:
    output:
        os.path.join(config["results_dir"], "dbs/crap/crap_processed.fasta")
    log:
        "logs/crap_processing.log"
    params:
        url="ftp://ftp.thegpm.org/fasta/cRAP/crap.fasta",
        prefix=config["crap"]["prefix"]
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname '{output}')" "$(dirname '{log}')"
        
        TMP_CRAP=$(mktemp)
        curl --noproxy "*" -L -f --connect-timeout 30 --max-time 300 --retry 3 \
            "{params.url}" -o "$TMP_CRAP" 2> "{log}"
            
        awk -v p="{params.prefix}" '/^>/ {{print ">" p substr($0,2)}} !/^>/ {{print}}' "$TMP_CRAP" > "{output}"
        rm -f "$TMP_CRAP"
        """
# uses /tmp to isolate raw file before processing and remove afterwards, match FASTA header lines with '/^>/ {{print ">" p substr($0,2)}}'
# matches all lines not beginning with > and output without modifications: '!/^>/ {{print}}'


# CARD
rule download_card:
    output:
        fasta=os.path.join(config["results_dir"], "dbs/card/card_downloaded.fasta"),
        # ARO accession -> AMR Gene Family, Drug Class, Resistance Mechanism (used for the AMR annotation)
        aro_index=os.path.join(config["results_dir"], "dbs/card/aro_index.tsv")
    log:
        "logs/card_download.log"
    params:
        # protein models only, the nucleotide FASTAs in the archive must not end up in the protein database
        target_files="protein_fasta_protein_homolog_model.fasta" if config["card"]["only_homolog_models"] else "protein_fasta_*.fasta"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname '{output.fasta}')" "$(dirname '{log}')"
        TMP_DIR=$(mktemp -d -p "$(dirname '{output.fasta}')")

        curl -L -f --connect-timeout 30 --max-time 600 --retry 3 \
            "{config[card][url]}" -o "$TMP_DIR/card_data.tar.bz2" 2> "{log}"
        tar -xjf "$TMP_DIR/card_data.tar.bz2" -C "$TMP_DIR"

        find "$TMP_DIR" -name "{params.target_files}" -exec cat {{}} + > "{output.fasta}" 2>> "{log}"
        mv "$TMP_DIR/aro_index.tsv" "{output.aro_index}"
        rm -rf "$TMP_DIR"
        """
# unpack archived database bundle into a temp dir next to the output, keep the protein FASTA(s) and the ARO index

# Concatenate all databases from above into sinlge fasta
rule build_complete_db:
    input:
        eskape=expand(os.path.join(config["results_dir"], "dbs/eskape/{sp}_downloaded.fasta"), sp=config["eskape_species"].keys()),
        crap=os.path.join(config["results_dir"], "dbs/crap/crap_processed.fasta"),
        card=os.path.join(config["results_dir"], "dbs/card/card_downloaded.fasta")
    output:
        os.path.join(config["results_dir"], "dbs/final/automated_final_db.fasta")
    shell:
        """
        mkdir -p "$(dirname '{output}')"
        cat {input.eskape} {input.crap} {input.card} > {output}
        """
