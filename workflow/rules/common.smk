import glob
import os
import pandas as pd
from snakemake.exceptions import WorkflowError

RESULTS = config["results_dir"]

###
### Samples and metadata
###

# "raw": Thermo .raw files (-> mzML), "d": Bruker timsTOF .d folders (diaPASEF), read as they are
INPUT_FORMAT = config.get("input_format", "raw")
if INPUT_FORMAT not in ("raw", "d"):
    raise WorkflowError(f"input_format must be raw or d, not '{INPUT_FORMAT}'.")

if INPUT_FORMAT == "raw":
    SAMPLES, = glob_wildcards(os.path.join(config["data_dir"], "{sample}.raw"))
else:
    # .d is a folder; glob_wildcards would also match the files inside it
    SAMPLES = sorted(os.path.basename(p)[:-2] for p in glob.glob(os.path.join(config["data_dir"], "*.d"))
                     if os.path.isdir(p))


def dia_input(wildcards):
    """The DIA run as DIA-NN reads it: the converted mzML, or the timsTOF .d folder itself."""
    if INPUT_FORMAT == "d":
        return os.path.join(config["data_dir"], f"{wildcards.sample}.d")
    return os.path.join(RESULTS, "mzml", f"{wildcards.sample}.mzML")

_metadata_config = config.get("metadata") or {}
METADATA_FILE = _metadata_config.get("file") or ""
USE_METADATA_FOR_AIM2 = bool(_metadata_config.get("use_for_aim2", False))

if METADATA_FILE and not os.path.exists(METADATA_FILE):
    raise WorkflowError(f"Metadata file '{METADATA_FILE}' from the config does not exist.")


def read_metadata_taxids():
    """{sample: taxid} from the metadata file, sample names without .raw/.mzML/.d; rows without a TaxID are left out."""
    if not open(METADATA_FILE).read().strip():
        return {}
    df = pd.read_csv(METADATA_FILE, sep="\t", dtype=str)
    df.columns = [c.strip().lower() for c in df.columns]
    sample_col = next((c for c in df.columns if c in ["sample_id", "sample", "sampleid"]), None)
    taxid_col = next((c for c in df.columns if c in ["confirmed_taxid", "taxid", "tax_id"]), None)
    if not sample_col or not taxid_col:
        raise WorkflowError(f"Metadata '{METADATA_FILE}' needs a Sample_ID and a Confirmed_TaxID column.")
    df = df.dropna(subset=[sample_col, taxid_col])
    samples = df[sample_col].str.strip().str.replace(r"\.(raw|mzML|d)$", "", regex=True)
    taxids = df[taxid_col].str.strip()
    return {s: t for s, t in zip(samples, taxids) if s and t}


METADATA_TAXIDS = read_metadata_taxids() if METADATA_FILE else {}

# A metadata file without any sample is treated like no metadata: the species come from Aim 1
if METADATA_FILE and not METADATA_TAXIDS:
    print(f"WARNING: metadata file '{METADATA_FILE}' lists no sample with a TaxID, it is ignored.")
    METADATA_FILE = ""
if USE_METADATA_FOR_AIM2 and not METADATA_FILE:
    raise WorkflowError("metadata: use_for_aim2 is true, but no metadata file (or one without samples) is given.")

# When the metadata drives Aim 2, only samples that are listed there can be processed
if USE_METADATA_FOR_AIM2:
    _missing = sorted(s for s in SAMPLES if s not in METADATA_TAXIDS)
    if _missing:
        print(f"WARNING: no TaxID in the metadata for {_missing}, these samples are skipped.")
    SAMPLES = [s for s in SAMPLES if s in METADATA_TAXIDS]

###
### Species identification (Aim 1) settings
###

_dia_to_dda = config["species_id"]["dia_to_dda"]
if INPUT_FORMAT == "d":
    # diaPASEF: diaTracer is the only DIA -> pseudo-DDA step, dia_to_dda and aim2_source do not apply
    SPECIES_ID_METHODS = ["diatracer"]
    AIM2_METHOD = "diatracer"
elif _dia_to_dda == "both":
    SPECIES_ID_METHODS = ["diaumpire", "msfragger_dia"]
    AIM2_METHOD = config["species_id"]["aim2_source"]
elif _dia_to_dda in ("diaumpire", "msfragger_dia"):
    SPECIES_ID_METHODS = [_dia_to_dda]
    AIM2_METHOD = _dia_to_dda
else:
    raise WorkflowError(f"species_id: dia_to_dda must be diaumpire, msfragger_dia or both, not '{_dia_to_dda}'.")
if AIM2_METHOD not in SPECIES_ID_METHODS:
    raise WorkflowError(f"species_id: aim2_source must be diaumpire or msfragger_dia, not '{AIM2_METHOD}'.")


def get_taxid(sample):
    """TaxID used for the targeted search of a sample: metadata or the Aim 1 result."""
    if USE_METADATA_FOR_AIM2:
        return METADATA_TAXIDS[sample]
    # Aim 1 decides at runtime -> checkpoint; raises until the taxon has been inferred
    taxon_tsv = checkpoints.infer_taxon.get(method=AIM2_METHOD, sample=sample).output.taxon
    return str(pd.read_csv(taxon_tsv, sep="\t", dtype=str)["taxid"].iloc[0])


def get_fasta_for_sample(wildcards):
    return os.path.join(RESULTS, f"dbs/consolidated_{get_taxid(wildcards.sample)}.fasta")


def get_spectral_lib_for_sample(wildcards):
    return os.path.join(RESULTS, f"library/spectral_library_{get_taxid(wildcards.sample)}.speclib")
