import os

# Downloads of the databases that go into every targeted database (Aim 2): cRAP and CARD.
# The proteome of the identified species is fetched by fetch_reference_proteome (species_id.smk).

# cRAP
rule process_crap:
    output:
        os.path.join(config["results_dir"], "dbs/crap/crap_processed.fasta")
    log:
        "logs/crap_processing.log"
    params:
        url=config["crap"]["url"],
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
