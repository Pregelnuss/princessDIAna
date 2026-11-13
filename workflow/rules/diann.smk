import os

rule download_diann_binary:
    output:
        bin=os.path.join(config["results_dir"], "bin", config["diann"]["internal_folder"], config["diann"]["binary_name"])
    log:
        "logs/diann/binary_download.log"
    params:
        tag=config["diann"]["release_tag"],
        zip_file=config["diann"]["zip_name"],
        folder=config["diann"]["internal_folder"]
    conda:
        "../envs/diann.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname '{output.bin}')" "$(dirname '{log}')"
        
        TMP_DIR=$(mktemp -d)
        URL="https://github.com/vdemichev/DiaNN/releases/download/{params.tag}/{params.zip_file}"
        
        curl -L -f "$URL" -o "$TMP_DIR/diann.zip" 2> "{log}"
        unzip -o -d "{config[results_dir]}/bin" "$TMP_DIR/diann.zip" >> "{log}" 2>&1
        chmod +x "{output.bin}"
        
        rm -rf "$TMP_DIR"
        """

rule generate_spectral_library:
    input:
        fasta=get_final_database,
        diann_executable=os.path.join(config["results_dir"], "bin", config["diann"]["internal_folder"], config["diann"]["binary_name"])
    output:
        lib=os.path.join(config["results_dir"], "library/spectral_library.speclib")
    log:
        "logs/diann/library_generation.log"
    benchmark:
        os.path.join(config["results_dir"], "benchmarks/diann/library_generation.tsv")
    threads: 8 
    shell:
        """
        set -euo pipefail
        
        LOCAL_TMP="results/diann_tmp"
        mkdir -p "$(dirname '{output.lib}')" "$(dirname '{log}')" "$LOCAL_TMP"
        
        {input.diann_executable} \
            --fasta "{input.fasta}" \
            --lib "" \
            --fasta-search \
            --predictor \
            --threads {threads} \
            --out-lib "{output.lib}" \
            --temp "$LOCAL_TMP" > "{log}" 2>&1
            
        rm -rf "$LOCAL_TMP"

	# Rename ouptut so it fits the scheme
	if [ -f "{output.lib}.predicted.speclib" ]; then
            mv "{output.lib}.predicted.speclib" "{output.lib}"
        elif [ -f "results/library/spectral_library.predicted.speclib" ]; then
            mv "results/library/spectral_library.predicted.speclib" "{output.lib}"
        fi
        """

rule diann_species_screen:
    input:
        spectra=dia_input,   # mzML, or the timsTOF .d folder (input_format: "d")
        lib=os.path.join(config["results_dir"], "library/spectral_library.speclib"),
        diann_executable=os.path.join(config["results_dir"], "bin", config["diann"]["internal_folder"], config["diann"]["binary_name"]),
        fasta=get_final_database,
    output:
        report=os.path.join(config["results_dir"], "species_screen/{sample}_report.parquet"),
    log:
        "logs/diann/species_screen_{sample}.log"
    benchmark:
        os.path.join(config["results_dir"], "benchmarks/diann/species_screen_{sample}.tsv")
    threads: 8
    shell:
        """
        set -euo pipefail

        OUT_DIR=$(dirname '{output.report}')
        LOCAL_TMP="results/diann_screen_tmp_{wildcards.sample}"
        mkdir -p "$OUT_DIR" "$(dirname '{log}')" "$LOCAL_TMP"

        {input.diann_executable} --verbose 2 --f "{input.spectra}" --lib "{input.lib}" --fasta "{input.fasta}" --threads {threads} --species-ids --species-genes --matrices --temp "$LOCAL_TMP" --out "{output.report}" > "{log}" 2>&1

        rm -rf "$LOCAL_TMP"

        # RESOLVE DIA-NN MULTI-EXTENSION MUTATIONS because fuck this
        # If DIA-NN forced its internal suffix extensions onto the --out string path:
        if [ -f "{output.report}.tsv" ]; then
            mv "{output.report}.tsv" "{output.report}"
        elif [ -f "{output.report}.parquet" ]; then
            mv "{output.report}.parquet" "{output.report}"
        elif [ -f "{config[results_dir]}/species_screen/{wildcards.sample}_report.tsv" ]; then
            mv "{config[results_dir]}/species_screen/{wildcards.sample}_report.tsv" "{output.report}"
        fi
        """


##### USE THIS FOR PART 2 AND BASICALLY DISREGARD ALL ABOVE 
rule generate_spectral_library2:
    input:
        # Directly reference the consolidated database output from the previous consolidation rule
        fasta=os.path.join(config["results_dir"], "dbs/consolidated_{taxid}.fasta"),
        diann_executable=os.path.join(config["results_dir"], "bin", config["diann"]["internal_folder"], config["diann"]["binary_name"])
    output:
        lib=os.path.join(config["results_dir"], "library/spectral_library_{taxid}.speclib")
    log:
        os.path.join(config["results_dir"], "logs/diann/library_generation_{taxid}.log")
    benchmark:
        os.path.join(config["results_dir"], "benchmarks/diann/library_generation_{taxid}.tsv")
    conda:
        "../envs/diann.yaml"
    threads: 8
    params:
        extra=config["diann"]["library_args"]
    shell:
        """
        set -euo pipefail
        export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${{LD_LIBRARY_PATH:-}}"   # libgomp from the env
        
        # one temp dir per TaxID, libraries of different species can be built in parallel
        LOCAL_TMP="{config[results_dir]}/diann_tmp_lib_{wildcards.taxid}"
        mkdir -p "$(dirname '{output.lib}')" "$(dirname '{log}')" "$LOCAL_TMP"
        
        {input.diann_executable} \\
            --fasta "{input.fasta}" \\
            --lib "" \\
            --fasta-search \\
            --predictor \\
            {params.extra} \\
            --threads {threads} \\
            --out-lib "{output.lib}" \\
            --temp "$LOCAL_TMP" > "{log}" 2>&1
            
        rm -rf "$LOCAL_TMP"

        # Rename output so it fits the scheme (DIA-NN sometimes appends .predicted.speclib)
        if [ -f "{output.lib}.predicted.speclib" ]; then
            mv "{output.lib}.predicted.speclib" "{output.lib}"
        elif [ -f "$(dirname '{output.lib}')/spectral_library_{wildcards.taxid}.predicted.speclib" ]; then
            mv "$(dirname '{output.lib}')/spectral_library_{wildcards.taxid}.predicted.speclib" "{output.lib}"
        fi
        
        # Final safety check to ensure the file exists and is not empty
        if [ ! -s "{output.lib}" ]; then
            echo "ERROR: Spectral library generation failed or produced an empty file."
            cat "{log}"
            exit 1
        fi
        """


rule run_dia_nn_search:
    input:
        spectra=dia_input,   # mzML, or the timsTOF .d folder (input_format: "d")
        lib=get_spectral_lib_for_sample,
        # The FASTA the library was predicted from: DIA-NN's protein inference and names follow the current
        # database instead of only the annotation stored in the library
        fasta=get_fasta_for_sample,
        diann_executable=os.path.join(config["results_dir"], "bin", config["diann"]["internal_folder"], config["diann"]["binary_name"])
    output:
        report=os.path.join(config["results_dir"], "diann/{sample}_report.parquet"),        pr_matrix=os.path.join(config["results_dir"], "diann/{sample}_pr_matrix.tsv"),
        pg_matrix=os.path.join(config["results_dir"], "diann/{sample}_pg_matrix.tsv")
    log:
        os.path.join(config["results_dir"], "logs/diann/search_{sample}.log")
    benchmark:
        os.path.join(config["results_dir"], "benchmarks/diann/search_{sample}.tsv")
    conda:
        "../envs/diann.yaml"
    threads: 8
    shell:
        r"""
        set -euo pipefail
        export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${{LD_LIBRARY_PATH:-}}"   # libgomp from the env
        
        # Use a sample-specific temp directory to prevent collisions in parallel runs
        LOCAL_TMP="{config[results_dir]}/diann_tmp_{wildcards.sample}"
        mkdir -p "$(dirname '{output.report}')" "$(dirname '{log}')" "$LOCAL_TMP"
        
        # Run DIA-NN search
        {input.diann_executable} \
            --f "{input.spectra}" \
            --lib "{input.lib}" \
            --fasta "{input.fasta}" \
            --out "{output.report}" \
            --qvalue 0.01 \
            --matrices \
            --threads {threads} \
            --temp "$LOCAL_TMP" > "{log}" 2>&1
            
        rm -rf "$LOCAL_TMP"

        # Stripping .parquet instead of _report.tsv
        BASENAME=$(basename "{output.report}" _report.parquet)
        DIRNAME=$(dirname "{output.report}")
        
        if [ -f "${{DIRNAME}}/${{BASENAME}}_report.pr_matrix.tsv" ]; then
            mv "${{DIRNAME}}/${{BASENAME}}_report.pr_matrix.tsv" "{output.pr_matrix}"
        fi
        
        if [ -f "${{DIRNAME}}/${{BASENAME}}_report.pg_matrix.tsv" ]; then
            mv "${{DIRNAME}}/${{BASENAME}}_report.pg_matrix.tsv" "{output.pg_matrix}"
        fi
        
        # Final safety check to ensure the main report exists and is not empty
        if [ ! -s "{output.report}" ]; then
            echo "ERROR: DIA-NN search failed or produced an empty report."
            cat "{log}"
            exit 1
        fi
        """