# 3. Fetch UniProt Proteome for a specific TaxID
# Uses the pre-indexed local database for speed and reliability
rule fetch_uniprot_by_taxid:
    input:
        grouped_json="results/metadata/grouped_by_taxid.json",
        uniprot_db="resources/dbs/uniprot_sprot.fasta",
        taxid_map="resources/dbs/uniprot_taxid_map.tsv"
    output:
        fasta="results/dbs/uniprot_{taxid}.fasta"
    conda:
        "../envs/seqkit.yaml"
    params:
        taxid=lambda wildcards: wildcards.taxid
    shell:
            r"""
            awk -v taxid="{params.taxid}" '$2 == taxid {{print $1}}' {input.taxid_map} > {output.fasta}.tmp_acc.txt

            if [ -s {output.fasta}.tmp_acc.txt ]; then
                seqkit grep --id-regexp "\|([^\|]+)\|" -f {output.fasta}.tmp_acc.txt {input.uniprot_db} -o {output.fasta}
            else
                touch {output.fasta}
            fi

            rm -f {output.fasta}.tmp_acc.txt
            """
        
# 4. Consolidation Rule: Merge, Deduplicate, and Format
rule consolidate_amr_database:
    input:
        uniprot="results/dbs/uniprot_{taxid}.fasta",
        card="resources/dbs/card_proteins.fasta",
        crap="resources/dbs/crap.fasta"
    output:
        consolidated="results/dbs/consolidated_{taxid}.fasta"
    conda:
        "../envs/seqkit.yaml"
    shell:
        """
        # Concatenate all databases
        cat {input.uniprot} {input.card} {input.crap} > {output.consolidated}.tmp
        
        # Deduplicate sequences (keeping the first header encountered) using seqkit
        seqkit rmdup -s {output.consolidated}.tmp -o {output.consolidated}
        rm {output.consolidated}.tmp
        """