rule validate_and_group_metadata:
    input:
        metadata="resources/metadata/sample_metadata.tsv",
        mzml_dir="results/mzml"
    output:
        validated_tsv="results/metadata/validated_metadata.tsv",
        grouped_json="results/metadata/grouped_by_taxid.json"
    script:
        "../scripts/validate_and_group.py"