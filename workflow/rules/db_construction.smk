# 3. The proteome of the identified TaxID (results/dbs/uniprot_{taxid}.fasta) is fetched by
#    rule fetch_reference_proteome in species_id.smk

# 4. Consolidation Rule: Merge, Deduplicate, and Format
rule consolidate_amr_database:
    input:
        uniprot=os.path.join(config["results_dir"], "dbs/uniprot_{taxid}.fasta"),
        card=os.path.join(config["results_dir"], "dbs/card/card_downloaded.fasta"),
        crap=os.path.join(config["results_dir"], "dbs/crap/crap_processed.fasta")
    output:
        consolidated=os.path.join(config["results_dir"], "dbs/consolidated_{taxid}.fasta")
    conda:
        "../envs/seqkit.yaml"
    shell:
        """
        # Concatenate all databases, CARD first: seqkit keeps the first header of identical sequences, so an
        # AMR protein that is also in the proteome (e.g. AcrB, chromosomal ADC/OXA-51) keeps its CARD header
        cat {input.card} {input.uniprot} {input.crap} > {output.consolidated}.tmp

        # Deduplicate sequences (keeping the first header encountered) using seqkit
        seqkit rmdup -s {output.consolidated}.tmp -o {output.consolidated}
        rm {output.consolidated}.tmp
        """
