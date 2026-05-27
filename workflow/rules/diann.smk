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
