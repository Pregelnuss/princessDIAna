import os
from urllib.parse import quote

# Aim 1: species identification with a FragPipe-style two-pass approach.
# mzML -> (DIA-Umpire pseudo-MS/MS | direct MSFragger-DIA) -> MSFragger -> Philosopher -> dominant taxon.
# timsTOF .d -> diaTracer pseudo-MS/MS -> MSFragger (DDA mode) -> Philosopher -> dominant taxon.
# The inferred TaxID feeds pass 2 (reference proteome + CARD + cRAP -> DIA-NN), see get_taxid() in common.smk.

SPECIES_ID = os.path.join(RESULTS, "species_id")
PASS1_TARGET = os.path.join(SPECIES_ID, f"db/pass1_{config['species_id']['pass1_db']}.fasta")
PASS1_DB = os.path.join(SPECIES_ID, "db/pass1_decoy_contam.fasta")   # + decoys and contaminants
DIAUMPIRE_JAR = os.path.join(RESULTS, "bin", f"DIA_Umpire_SE-{config['tools']['diaumpire_version']}.jar")
PEP_SPLIT_SCRIPT = os.path.join(RESULTS, "bin", "msfragger_pep_split.py")
TAXDUMP = os.path.join(RESULTS, "dbs/taxdump")

# This could have been done cleaner but okay

wildcard_constraints:
    method="diaumpire|msfragger_dia|diatracer"

# When on HPC in theory no problem if enough mem is allocated, locally it's tougher.
def java_mem_mb(xmx):
    """Memory to request for a Java job from its heap setting ("10G -XX:+UseSerialGC" -> 10G + 25%)."""
    heap = xmx.split()[0].upper()
    gb = float(heap[:-1]) / (1024 if heap.endswith("M") else 1) if heap[-1] in "GM" else float(heap) / 1024**3
    return int(gb * 1024 * 1.25)


def msfragger_xmx(wildcards):
    return config["tools"]["msfragger_dia_xmx" if wildcards.method == "msfragger_dia" else "java_xmx"]


def diatracer_jar(wildcards):
    """Path to the user-provided diaTracer jar, checked only when diaTracer is needed."""
    jar = config["tools"]["diatracer_jar"]
    if not os.path.exists(jar):
        raise WorkflowError(
            f"diaTracer jar '{jar}' not found. Download diaTracer (academic license) from "
            "https://msfragger-upgrader.nesvilab.org/diatracer/ and set tools: diatracer_jar in the config."
        )
    return jar


def bruker_libs():
    """Bruker's native timsTOF libraries, by default ext/bruker of the MSFragger download."""
    libs = config["tools"].get("bruker_libs") or os.path.join(os.path.dirname(config["tools"]["msfragger_jar"]), "ext", "bruker")
    if not os.path.isdir(libs):
        raise WorkflowError(
            f"Bruker libraries '{libs}' not found. They come with the MSFragger zip (ext/bruker), "
            "or set tools: bruker_libs in the config."
        )
    return os.path.abspath(libs)


def msfragger_jar(wildcards):
    """Path to the user-provided MSFragger jar, checked only when a search is needed."""
    jar = config["tools"]["msfragger_jar"]
    if not os.path.exists(jar):
        raise WorkflowError(
            f"MSFragger jar '{jar}' not found. Download MSFragger (academic license) from "
            "https://msfragger-upgrader.nesvilab.org/upgrader/ and set tools: msfragger_jar in the config."
        )
    return jar


def pass1_queries():
    """UniProtKB queries for the pass-1 database, one per TaxID."""
    db = config["species_id"]["pass1_db"]
    if db == "swissprot_bacteria":
        extra = "(reviewed:true)"
    elif db == "reference_proteomes":
        extra = "(keyword:KW-1185)"
    else:
        raise WorkflowError(f"species_id: pass1_db must be swissprot_bacteria or reference_proteomes, not '{db}'.")
    return [quote(f"(taxonomy_id:{t}) AND {extra}") for t in config["species_id"]["pass1_taxids"]]


def msfragger_spectra(wildcards):
    if wildcards.method == "diaumpire":
        return expand(os.path.join(SPECIES_ID, "diaumpire/{sample}/{sample}_Q{q}.mzML"), sample=wildcards.sample, q=[1, 2, 3])
    if wildcards.method == "diatracer":
        return [os.path.join(SPECIES_ID, f"diatracer/{wildcards.sample}/{wildcards.sample}_diatracer.mzML")]
    return [os.path.join(RESULTS, "mzml", f"{wildcards.sample}.mzML")]


def msfragger_params(wildcards):
    key = {"diaumpire": "msfragger_dda_params", "diatracer": "msfragger_diatracer_params",
           "msfragger_dia": "msfragger_dia_params"}[wildcards.method]
    return config["species_id"][key]


###
### Downloads
###

rule download_pass1_db:
    output:
        PASS1_TARGET
    log:
        "logs/species_id/download_pass1_db.log"
    params:
        base_url=config["uniprot"]["base_url"],
        endpoint=config["uniprot"]["stream_endpoint"],
        queries=pass1_queries()
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname '{output}')" "$(dirname '{log}')"
        : > "{output}.tmp"

        for QUERY in {params.queries}; do
            curl -L -f --connect-timeout 30 --retry 3 \
                "{params.base_url}{params.endpoint}?format=fasta&compressed=true&query=$QUERY" 2>> "{log}" \
                | gunzip -c >> "{output}.tmp"
        done

        if [ ! -s "{output}.tmp" ]; then
            echo "ERROR: pass-1 database download failed or is empty" >&2
            exit 1
        fi
        mv "{output}.tmp" "{output}"
        """
# --max-time is left out on purpose, the reference proteome download can take hours


# Target + decoy (rev_) + Philosopher contaminants (contam_), as FragPipe does it
rule pass1_decoy_db:
    input:
        PASS1_TARGET
    output:
        PASS1_DB
    log:
        "logs/species_id/pass1_decoy_db.log"
    conda:
        "../envs/fragpipe.yaml"
    params:
        fasta=lambda wildcards, input: os.path.abspath(input[0]),
        out=lambda wildcards, output: os.path.abspath(output[0]),
    shell:
        """
        set -euo pipefail
        LOG=$(realpath -m '{log}')    # absolute, the job cd's into its work directory
        mkdir -p "$(dirname "$LOG")"
        TMP_DIR=$(mktemp -d -p "$(dirname '{params.out}')")
        cd "$TMP_DIR"

        philosopher workspace --init --nocheck > "$LOG" 2>&1
        philosopher database --custom "{params.fasta}" --contam >> "$LOG" 2>&1
        mv ./*.fas "{params.out}"

        cd - > /dev/null
        rm -rf "$TMP_DIR"
        """


rule download_diaumpire:
    output:
        DIAUMPIRE_JAR
    log:
        "logs/species_id/download_diaumpire.log"
    params:
        version=config["tools"]["diaumpire_version"]
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname '{output}')" "$(dirname '{log}')"
        curl -L -f --retry 3 -o "{output}" \
            "https://github.com/Nesvilab/DIA-Umpire/releases/download/v{params.version}/DIA_Umpire_SE-{params.version}.jar" 2> "{log}"
        """


# FragPipe's script to search a database too large for memory in several parts
rule download_msfragger_split_script:
    output:
        PEP_SPLIT_SCRIPT
    log:
        "logs/species_id/download_msfragger_split.log"
    params:
        version=config["tools"]["fragpipe_version"]
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname '{output}')" "$(dirname '{log}')"
        curl -L -f --retry 3 -o "{output}" \
            "https://raw.githubusercontent.com/Nesvilab/FragPipe/{params.version}/tools/msfragger_pep_split.py" 2> "{log}"
        """


# NCBI taxonomy, to sum up the OX= TaxIDs (often strains) at species level
rule download_taxdump:
    output:
        nodes=os.path.join(TAXDUMP, "nodes.dmp"),
        names=os.path.join(TAXDUMP, "names.dmp"),
        merged=os.path.join(TAXDUMP, "merged.dmp")
    log:
        "logs/species_id/download_taxdump.log"
    shell:
        """
        set -euo pipefail
        OUT_DIR=$(dirname '{output.nodes}')
        mkdir -p "$OUT_DIR" "$(dirname '{log}')"
        curl -L -f --retry 3 "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz" 2> "{log}" \
            | tar -xz -C "$OUT_DIR" nodes.dmp names.dmp merged.dmp
        """


###
### Pass 1: search
###

# DIA -> pseudo-DDA. Writes {sample}_Q1-3.mzML (and .mgf) next to the input, so it runs on a symlink in its own directory.
rule diaumpire_se:
    input:
        mzml=os.path.join(RESULTS, "mzml/{sample}.mzML"),
        jar=DIAUMPIRE_JAR,
        params=config["species_id"]["diaumpire_params"]
    output:
        expand(os.path.join(SPECIES_ID, "diaumpire/{{sample}}/{{sample}}_Q{q}.mzML"), q=[1, 2, 3])
    log:
        "logs/species_id/diaumpire_{sample}.log"
    benchmark:
        os.path.join(RESULTS, "benchmarks/species_id/diaumpire_{sample}.tsv")
    conda:
        "../envs/fragpipe.yaml"
    threads: 8
    resources:
        mem_mb=java_mem_mb(config["tools"]["java_xmx"])   # SLURM request follows the Java heap
    params:
        workdir=lambda wildcards: os.path.abspath(os.path.join(SPECIES_ID, f"diaumpire/{wildcards.sample}")),
        mzml=lambda wildcards, input: os.path.abspath(input.mzml),
        jar=lambda wildcards, input: os.path.abspath(input.jar),
        xmx=config["tools"]["java_xmx"]
    shell:
        """
        set -euo pipefail
        LOG=$(realpath -m '{log}')    # absolute, the job cd's into its work directory
        mkdir -p "{params.workdir}" "$(dirname "$LOG")"
        sed "s|__THREADS__|{threads}|" "{input.params}" > "{params.workdir}/diaumpire_se.params"
        ln -sf "{params.mzml}" "{params.workdir}/{wildcards.sample}.mzML"
        cd "{params.workdir}"

        java -Xmx{params.xmx} -jar "{params.jar}" "{wildcards.sample}.mzML" diaumpire_se.params > "$LOG" 2>&1

        # Only the pseudo-MS/MS spectra as mzML are needed, the rest (mgf copies, mzXML copy, index files, peaks) is large
        rm -rf "{wildcards.sample}.mzXML" "{wildcards.sample}"_Peak "{wildcards.sample}".*FS \
               "{wildcards.sample}".ScanClusterMapping_Q* "{wildcards.sample}"_*.ser "{wildcards.sample}.mzML" \
               "{wildcards.sample}"_Q*.mgf
        """


# timsTOF diaPASEF -> pseudo-DDA (FragPipe's CmdDiaTracer). The .d is symlinked into the work directory, so
# {sample}_diatracer.mzML ends up there whether diaTracer writes next to the input or into --workDir.
rule diatracer:
    input:
        d=os.path.join(config["data_dir"], "{sample}.d"),
        jar=diatracer_jar
    output:
        os.path.join(SPECIES_ID, "diatracer/{sample}/{sample}_diatracer.mzML")
    log:
        "logs/species_id/diatracer_{sample}.log"
    benchmark:
        os.path.join(RESULTS, "benchmarks/species_id/diatracer_{sample}.tsv")
    conda:
        "../envs/fragpipe.yaml"
    threads: 8
    resources:
        mem_mb=java_mem_mb(config["tools"]["diatracer_xmx"])   # SLURM request follows the Java heap
    params:
        workdir=lambda wildcards: os.path.abspath(os.path.join(SPECIES_ID, f"diatracer/{wildcards.sample}")),
        d=lambda wildcards, input: os.path.abspath(input.d),
        jar=lambda wildcards, input: os.path.abspath(input.jar),
        bruker_libs=lambda wildcards: bruker_libs(),
        xmx=config["tools"]["diatracer_xmx"],
        license=f"--license {os.path.abspath(config['tools']['msfragger_license'])}" if config["tools"]["msfragger_license"] else "",
        mass_defect_filter=1 if config["species_id"]["diatracer"]["mass_defect_filter"] else 0,
        dt=config["species_id"]["diatracer"]
    shell:
        """
        set -euo pipefail
        LOG=$(realpath -m '{log}')    # absolute, the job cd's into its work directory
        rm -rf "{params.workdir}"
        mkdir -p "{params.workdir}" "$(dirname "$LOG")"
        ln -s "{params.d}" "{params.workdir}/{wildcards.sample}.d"
        cd "{params.workdir}"

        java -Djava.awt.headless=true -Xmx{params.xmx} -Dlibs.bruker.dir="{params.bruker_libs}" \
            -jar "{params.jar}" {params.license} \
            --dFilePath "{params.workdir}/{wildcards.sample}.d" \
            --workDir "{params.workdir}" \
            --threadNum {threads} \
            --writeInter 0 \
            --deltaApexIM {params.dt[delta_apex_im]} \
            --deltaApexRT {params.dt[delta_apex_rt]} \
            --massDefectFilter {params.mass_defect_filter} \
            --massDefectOffset {params.dt[mass_defect_offset]} \
            --ms1MS2Corr {params.dt[ms1_ms2_corr]} \
            --RFMax {params.dt[rf_max]} > "$LOG" 2>&1

        rm -f "{wildcards.sample}.d"
        test -s "{wildcards.sample}_diatracer.mzML"    # fail here if diaTracer wrote nothing
        """


# MSFragger writes the pepXML next to the spectra -> symlinks in a per-sample directory
rule msfragger_search:
    input:
        spectra=msfragger_spectra,
        fasta=PASS1_DB,
        params=msfragger_params,
        jar=msfragger_jar,
        split_script=PEP_SPLIT_SCRIPT
    output:
        touch(os.path.join(SPECIES_ID, "{method}/{sample}/search/msfragger.done"))
    log:
        "logs/species_id/msfragger_{method}_{sample}.log"
    benchmark:
        os.path.join(RESULTS, "benchmarks/species_id/msfragger_{method}_{sample}.tsv")
    conda:
        "../envs/fragpipe.yaml"
    threads: 8
    resources:
        mem_mb=lambda wildcards: java_mem_mb(msfragger_xmx(wildcards))   # SLURM request follows the Java heap
    params:
        workdir=lambda wildcards: os.path.abspath(os.path.join(SPECIES_ID, f"{wildcards.method}/{wildcards.sample}/search")),
        spectra=lambda wildcards, input: " ".join(os.path.abspath(f) for f in input.spectra),
        fasta=lambda wildcards, input: os.path.abspath(input.fasta),
        jar=lambda wildcards, input: os.path.abspath(input.jar),
        split_script=lambda wildcards, input: os.path.abspath(input.split_script),
        # direct DIA search keeps the whole run in memory -> own heap and split settings
        xmx=msfragger_xmx,
        n_split=lambda wildcards: config["tools"]["msfragger_dia_db_split" if wildcards.method == "msfragger_dia" else "msfragger_db_split"],
        license=f"--license {os.path.abspath(config['tools']['msfragger_license'])}" if config["tools"]["msfragger_license"] else ""
    shell:
        """
        set -euo pipefail
        LOG=$(realpath -m '{log}')    # absolute, the job cd's into its work directory
        rm -rf "{params.workdir}"
        mkdir -p "{params.workdir}" "$(dirname "$LOG")"
        sed -e "s|__DATABASE__|{params.fasta}|" -e "s|__THREADS__|{threads}|" "{input.params}" > "{params.workdir}/fragger.params"

        SPECTRA=""
        for f in {params.spectra}; do
            ln -s "$f" "{params.workdir}/$(basename "$f")"
            SPECTRA="$SPECTRA $(basename "$f")"
        done
        cd "{params.workdir}"

        if [ {params.n_split} -gt 1 ]; then
            # The split script calibrates against the whole database in one index, which defeats the
            # split and runs out of memory -> no mass calibration when the database is split
            sed -i 's/^calibrate_mass = [12]/calibrate_mass = 0/' fragger.params
            echo "Database split into {params.n_split} parts: calibrate_mass set to 0" > "$LOG"
            python "{params.split_script}" {params.n_split} "java -Xmx{params.xmx} -jar" "{params.jar}" \
                fragger.params $SPECTRA {params.license} >> "$LOG" 2>&1
        else
            java -Xmx{params.xmx} -jar "{params.jar}" {params.license} fragger.params $SPECTRA > "$LOG" 2>&1
        fi

        ls ./*.pepXML > /dev/null    # fail here if MSFragger wrote nothing
        """


# PeptideProphet -> ProteinProphet -> FDR filter -> report, in its own Philosopher workspace
rule philosopher:
    input:
        search=os.path.join(SPECIES_ID, "{method}/{sample}/search/msfragger.done"),
        fasta=PASS1_DB
    output:
        psm=os.path.join(SPECIES_ID, "{method}/{sample}/philosopher/psm.tsv"),
        peptide=os.path.join(SPECIES_ID, "{method}/{sample}/philosopher/peptide.tsv"),
        protein=os.path.join(SPECIES_ID, "{method}/{sample}/philosopher/protein.tsv")
    log:
        "logs/species_id/philosopher_{method}_{sample}.log"
    benchmark:
        os.path.join(RESULTS, "benchmarks/species_id/philosopher_{method}_{sample}.tsv")
    conda:
        "../envs/fragpipe.yaml"
    threads: 4
    params:
        searchdir=lambda wildcards: os.path.abspath(os.path.join(SPECIES_ID, f"{wildcards.method}/{wildcards.sample}/search")),
        workdir=lambda wildcards: os.path.abspath(os.path.join(SPECIES_ID, f"{wildcards.method}/{wildcards.sample}/philosopher")),
        fasta=lambda wildcards, input: os.path.abspath(input.fasta),
        peptideprophet=config["species_id"]["peptideprophet"],
        proteinprophet=config["species_id"]["proteinprophet"],
        filter=config["species_id"]["filter"]
    shell:
        """
        set -euo pipefail
        LOG=$(realpath -m '{log}')    # absolute, the job cd's into its work directory
        mkdir -p "{params.workdir}" "$(dirname "$LOG")"
        cd "{params.workdir}"
        rm -rf .meta ./*.pepXML ./*.pep.xml ./*.prot.xml
        ln -s "{params.searchdir}"/*.pepXML .

        philosopher workspace --init --nocheck > "$LOG" 2>&1
        philosopher database --annotate "{params.fasta}" --prefix rev_ >> "$LOG" 2>&1
        philosopher peptideprophet {params.peptideprophet} --decoy rev_ --database "{params.fasta}" \
            ./*.pepXML >> "$LOG" 2>&1
        philosopher proteinprophet {params.proteinprophet} --output combined ./interact-*.pep.xml >> "$LOG" 2>&1
        philosopher filter {params.filter} --tag rev_ --pepxml . --protxml combined.prot.xml >> "$LOG" 2>&1
        philosopher report >> "$LOG" 2>&1
        philosopher workspace --clean --nocheck >> "$LOG" 2>&1
        """


###
### Taxon inference
###

# Checkpoint: the TaxID is only known after this ran, get_taxid() in common.smk reads it
checkpoint infer_taxon:
    input:
        peptide=os.path.join(SPECIES_ID, "{method}/{sample}/philosopher/peptide.tsv"),
        fasta=PASS1_TARGET,   # proteins not in here are Philosopher's contaminants
        nodes=os.path.join(TAXDUMP, "nodes.dmp"),
        names=os.path.join(TAXDUMP, "names.dmp"),
        merged=os.path.join(TAXDUMP, "merged.dmp")
    output:
        taxa=os.path.join(SPECIES_ID, "{method}/{sample}/taxa.tsv"),
        taxon=os.path.join(SPECIES_ID, "{method}/{sample}/taxon.tsv")
    log:
        "logs/species_id/infer_taxon_{method}_{sample}.log"
    conda:
        "../envs/fragpipe.yaml"
    params:
        rank=config["species_id"]["rank"],
        min_specific_peptides=config["species_id"]["min_specific_peptides"],
        min_fraction=config["species_id"]["min_fraction"]
    script:
        "../scripts/infer_taxon.py"


# Overview over all samples and methods, compared with the metadata if there is any
rule species_id_summary:
    input:
        taxa=expand(os.path.join(SPECIES_ID, "{method}/{sample}/taxon.tsv"), method=SPECIES_ID_METHODS, sample=SAMPLES),
        nodes=os.path.join(TAXDUMP, "nodes.dmp"),
        names=os.path.join(TAXDUMP, "names.dmp"),
        merged=os.path.join(TAXDUMP, "merged.dmp")
    output:
        os.path.join(SPECIES_ID, "summary.tsv")
    log:
        "logs/species_id/summary.log"
    conda:
        "../envs/fragpipe.yaml"
    params:
        metadata=METADATA_TAXIDS,
        aim2_method=AIM2_METHOD
    script:
        "../scripts/summarize_species_id.py"


###
### Pass 2: fetch the proteome of the identified taxon
###

rule fetch_reference_proteome:
    output:
        os.path.join(RESULTS, "dbs/uniprot_{taxid}.fasta")
    log:
        "logs/species_id/fetch_reference_proteome_{taxid}.log"
    conda:
        "../envs/fragpipe.yaml"
    params:
        base_url=config["uniprot"]["base_url"],
        max_proteomes=config["species_id"]["max_reference_proteomes"]
    script:
        "../scripts/fetch_reference_proteome.py"


# Plots of Aim 1: dominant taxon per sample and, with metadata, agreement and the disagreeing samples
SPECIES_PLOTS = {"overview": os.path.join(SPECIES_ID, "plots/species_id_overview.png")}
if METADATA_FILE:
    SPECIES_PLOTS.update({
        "agreement": os.path.join(SPECIES_ID, "plots/species_id_agreement.png"),
        "mismatches": os.path.join(SPECIES_ID, "plots/species_id_mismatches.png"),
        "mismatch_table": os.path.join(SPECIES_ID, "plots/species_id_mismatches.tsv"),
    })

rule visualize_species_id:
    input:
        summary=os.path.join(SPECIES_ID, "summary.tsv"),
        taxa=expand(os.path.join(SPECIES_ID, "{method}/{sample}/taxa.tsv"), method=SPECIES_ID_METHODS, sample=SAMPLES),
        nodes=os.path.join(TAXDUMP, "nodes.dmp"),
        names=os.path.join(TAXDUMP, "names.dmp"),
        merged=os.path.join(TAXDUMP, "merged.dmp")
    output:
        **SPECIES_PLOTS
    log:
        "logs/species_id/visualize_species_id.log"
    conda:
        "../envs/visualization.yaml"
    script:
        "../scripts/visualize_species_id.py"


# Aim 1 report: summary, databases and search settings from the config, the species plots
# (sections: config reports: species_id). The sections JSON feeds the final report.
SPECIES_REPORT = os.path.join(RESULTS, "visualizations/species_id_report.html")
SPECIES_REPORT_SECTIONS = os.path.join(RESULTS, "visualizations/report_parts/species_id.json")

rule species_id_report:
    input:
        summary=os.path.join(SPECIES_ID, "summary.tsv"),
        **{k: v for k, v in SPECIES_PLOTS.items()},
        pass1_target=PASS1_TARGET,
        pass1_db=PASS1_DB,
        nodes=os.path.join(TAXDUMP, "nodes.dmp"),
        names=os.path.join(TAXDUMP, "names.dmp"),
        merged=os.path.join(TAXDUMP, "merged.dmp")
    output:
        html=SPECIES_REPORT,
        sections=SPECIES_REPORT_SECTIONS
    log:
        "logs/species_id/species_id_report.log"
    conda:
        "../envs/visualization.yaml"
    params:
        toggles=config.get("reports", {}).get("species_id", {}),
        species_id=config["species_id"],
        methods=SPECIES_ID_METHODS,
        aim2_method=AIM2_METHOD,
        use_metadata_for_aim2=USE_METADATA_FOR_AIM2,
        input_format=INPUT_FORMAT,
        tools=config["tools"],
        uniprot_url=config["uniprot"]["base_url"],
        params_files={m: config["species_id"][{"diaumpire": "msfragger_dda_params", "msfragger_dia": "msfragger_dia_params",
                                               "diatracer": "msfragger_diatracer_params"}[m]] for m in SPECIES_ID_METHODS}
    script:
        "../scripts/report_species_id.py"
