import os
# On the HPC, proxies sometimes do things to forbid downloads, check http vs https, check if computing node has internet access, check if sites are blacklisted or ask for them to be whitelisted
# good luck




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


# CARD annotation for the interpretation of the AMR calls (rule new_amr_calls): the Antibiotic Resistance
# Ontology (gene -> antibiotics / drug classes it confers resistance to, antibiotic -> drug class) and CARD's
# pathogen abbreviations (the species prefixes of CARD model names such as Ecol_acrA). A separate rule, so
# that adding it does not change the outputs of download_card and does not rerun the searches.
# Note: both use CARD's "latest" release; the release can differ from the one of download_card if they are
# downloaded at different times (the versions are written to the log).
rule download_card_annotation:
    output:
        obo=os.path.join(config["results_dir"], "dbs/card/aro.obo"),
        pathogens=os.path.join(config["results_dir"], "dbs/card/shortname_pathogens.tsv")
    log:
        "logs/card_annotation_download.log"
    params:
        ontology_url=config["card"].get("ontology_url", "https://card.mcmaster.ca/latest/ontology")
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname '{output.obo}')" "$(dirname '{log}')"
        TMP_DIR=$(mktemp -d -p "$(dirname '{output.obo}')")
        curl -L -f --connect-timeout 30 --max-time 600 --retry 3             "{params.ontology_url}" -o "$TMP_DIR/ontology.tar.bz2" 2> "{log}"
        tar -xjf "$TMP_DIR/ontology.tar.bz2" -C "$TMP_DIR"
        curl -L -f --connect-timeout 30 --max-time 600 --retry 3             "{config[card][url]}" -o "$TMP_DIR/card_data.tar.bz2" 2>> "{log}"
        tar -xjf "$TMP_DIR/card_data.tar.bz2" -C "$TMP_DIR" ./shortname_pathogens.tsv ./card.json
        python3 -c "import json,sys; d=json.load(open(sys.argv[1])); print('CARD data version', d.get('_version'))"             "$TMP_DIR/card.json" >> "{log}"
        grep -m1 '^date:' "$TMP_DIR/aro.obo" | sed 's/^/ARO ontology /' >> "{log}" || true
        mv "$TMP_DIR/aro.obo" "{output.obo}"
        mv "$TMP_DIR/shortname_pathogens.tsv" "{output.pathogens}"
        rm -rf "$TMP_DIR"
        """
