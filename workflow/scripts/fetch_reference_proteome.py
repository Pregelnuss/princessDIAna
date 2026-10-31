"""
Pass 2: download the UniProt reference proteome(s) of a TaxID (descendants included, e.g. all
E. coli strains), the most complete one (BUSCO) first, then the largest.
Falls back to non-reference proteomes if the taxon has no reference proteome.
"""
import gzip
import re
import sys
import time
import urllib.request
from urllib.parse import quote

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

base_url = snakemake.params.base_url
taxid = snakemake.wildcards.taxid
max_proteomes = int(snakemake.params.max_proteomes)


def get(url, retries=3):
    for attempt in range(1, retries + 1):
        try:
            with urllib.request.urlopen(url, timeout=600) as response:
                return response.read()
        except OSError as e:
            print(f"Attempt {attempt} failed for {url}: {e}")
            if attempt == retries:
                raise
            time.sleep(10 * attempt)


def busco_complete(busco):
    """'C:99.5%[S:99.1%,D:0.5%],...' -> 99.5, 0 if missing."""
    match = re.match(r"C:([\d.]+)%", busco)
    return float(match.group(1)) if match else 0.0


def find_proteomes(proteome_type):
    """[(upid, organism, protein_count)], most complete (BUSCO) first, then largest."""
    query = quote(f"(taxonomy_id:{taxid}) AND (proteome_type:{proteome_type})")
    url = f"{base_url}/proteomes/search?query={query}&fields=upid,organism,protein_count,busco&format=tsv&size=500"
    rows = get(url).decode().strip().split("\n")[1:]
    proteomes = []
    for row in rows:
        upid, organism, count, busco = row.split("\t")
        proteomes.append((upid, organism, int(count or 0), busco_complete(busco)))
    proteomes.sort(key=lambda p: (p[3], p[2]), reverse=True)
    return [p[:3] for p in proteomes]


proteomes = find_proteomes("REFERENCE")
if not proteomes:
    print(f"WARNING: no reference proteome for TaxID {taxid}, using non-reference proteome(s).")
    proteomes = find_proteomes("NON_REFERENCE")
if not proteomes:
    raise ValueError(f"UniProt has no proteome for TaxID {taxid}.")
print(f"{len(proteomes)} proteomes found for TaxID {taxid}")

with open(snakemake.output[0], "wb") as out:
    for upid, organism, count in (proteomes[:max_proteomes] if max_proteomes > 0 else proteomes):
        print(f"Downloading {upid} ({organism}, {count} proteins)")
        query = quote(f"proteome:{upid}")
        fasta = gzip.decompress(get(f"{base_url}/uniprotkb/stream?query={query}&format=fasta&compressed=true"))
        out.write(fasta)
