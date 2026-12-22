#!/usr/bin/env python3
"""
Collect the per-stage numbers of a few isolates for the "journey" section of the thesis.

Run from the princessDIAna root on the HPC, inside the pipeline's conda env (needs pandas + pyarrow):

    python journey_metrics.py 21-00033 10-16 1080-16 57-15 > journey_metrics.tsv

Output: one long table (sample, stage, metric, value, source). Missing files give value "NA",
so the script never stops halfway. Paths follow config/config.yaml (data_dir, results_dir).

Can this be done in a nicer way? Sure. 

Did it get the results needed in a crunch? Also sure.
"""
import os
import re
import sys
import glob

import pandas as pd

# The species-identification results were the same for diaUmpire (longer CPU clock time) so it was completely scratched from evaluation and it is discondinued anyway.

DATA = "resources/data"
RES = "results"
METHOD = "msfragger_dia"
rows = []


def add(sample, stage, metric, value, source):
    rows.append((sample, stage, metric, value, source))


def safe(sample, stage, metric, source, fn):
    try:
        add(sample, stage, metric, fn(), source)
    except Exception as e:  # missing file, missing column, ...
        add(sample, stage, metric, f"NA ({type(e).__name__})", source)


def size_mb(path):
    return round(os.path.getsize(path) / 1e6, 1)


def count_spectra(mzml):
    """MS1 and MS2 spectra in an indexed mzML, by streaming the file once."""
    ms = {1: 0, 2: 0}
    pat = re.compile(r'MS:1000511" value="(\d)"')
    with open(mzml, errors="ignore") as fh:
        for line in fh:
            m = pat.search(line)
            if m:
                lvl = int(m.group(1))
                ms[lvl] = ms.get(lvl, 0) + 1
    return f"{ms.get(1, 0)} MS1 / {ms.get(2, 0)} MS2"


def bench(path):
    """Snakemake benchmark: wall time s, max RSS MB, CPU time s."""
    b = pd.read_csv(path, sep="\t").iloc[0]
    return f"{b['s']:.0f} s wall, {b['max_rss']:.0f} MB RSS, {b.get('cpu_time', float('nan')):.0f} s CPU"


def grep_log(path, pattern):
    with open(path, errors="ignore") as fh:
        hits = [l.strip() for l in fh if re.search(pattern, l)]
    return " | ".join(hits[-3:]) if hits else "no match"


for s in sys.argv[1:]:
    sid = os.path.join(RES, "species_id", METHOD, s)

    # 0  raw data
    raw = os.path.join(DATA, f"{s}.raw")
    mzml = os.path.join(RES, "mzml", f"{s}.mzML")
    safe(s, "0 raw", "raw file (MB)", raw, lambda: size_mb(raw))
    safe(s, "0 raw", "mzML (MB)", mzml, lambda: size_mb(mzml))
    safe(s, "0 raw", "spectra", mzml, lambda: count_spectra(mzml))

    # 1  species identification (pass 1)
    for kind in ("psm", "peptide", "protein"):
        p = os.path.join(sid, "philosopher", f"{kind}.tsv")
        safe(s, "1 species", f"{kind}s at 1% FDR", p, lambda p=p: len(pd.read_csv(p, sep="\t", low_memory=False)))
    log = f"logs/species_id/infer_taxon_{METHOD}_{s}.log"
    safe(s, "1 species", "taxon log", log, lambda: grep_log(log, r"contaminant peptides|Dominant|WARNING"))
    taxa = os.path.join(sid, "taxa.tsv")
    safe(s, "1 species", "top 3 taxa (specific peptides)", taxa,
         lambda: "; ".join(f"{r['name']}={r['specific_peptides']}"
                           for _, r in pd.read_csv(taxa, sep="\t").head(3).iterrows()))
    for step in ("msfragger", "philosopher"):
        b = f"benchmarks/species_id/{step}_{METHOD}_{s}.tsv"
        safe(s, "1 species", f"{step} runtime", b, lambda b=b: bench(b))

    # 2  targeted DIA-NN search
    rep = os.path.join(RES, "diann", f"{s}_report.parquet")

    def diann():
        r = pd.read_parquet(rep)
        r = r[r["Q.Value"] <= 0.01]
        out = {"precursors": r["Precursor.Id"].nunique(),
               "peptides": r["Stripped.Sequence"].nunique(),
               "protein groups": r["Protein.Group"].nunique()}
        if "PG.Q.Value" in r:
            out["protein groups (PG.Q<=0.01)"] = r.loc[r["PG.Q.Value"] <= 0.01, "Protein.Group"].nunique()
        card = r["Protein.Ids"].astype(str).str.contains("ARO:|card", case=False, regex=True)
        out["peptides with a CARD protein"] = r.loc[card, "Stripped.Sequence"].nunique()
        out["median PEP"] = round(float(r["PEP"].median()), 4)
        return "; ".join(f"{k}={v}" for k, v in out.items())

    safe(s, "2 DIA-NN", "precursor/peptide/protein counts (1% FDR)", rep, diann)
    b = f"benchmarks/diann/search_{s}.tsv"
    safe(s, "2 DIA-NN", "search runtime", b, lambda: bench(b))

    # 3  peptide-protein graph
    edges = os.path.join(RES, "inference", f"{s}_edges.parquet")

    def graph():
        e = pd.read_parquet(edges)
        return (f"edges={len(e)}; peptides={e['Peptide'].nunique()}; proteins={e['Protein_ID'].nunique()}; "
                f"shared peptides={(e.groupby('Peptide')['Protein_ID'].nunique() > 1).sum()}")

    safe(s, "3 graph", "graph size", edges, graph)
    log = f"logs/inference/build_graph_{s}.log"
    safe(s, "3 graph", "merged residues/edges (log)", log, lambda: grep_log(log, r"Merged|equivalent|collapsed"))
    b = f"benchmarks/inference/build_graph_{s}.tsv"
    safe(s, "3 graph", "graph runtime", b, lambda: bench(b))

    # 4  belief propagation
    conv = os.path.join(RES, "inference", f"{s}_noisy_or_convergence.tsv")
    safe(s, "4 BP", "iterations / final max change", conv,
         lambda: (lambda h: f"{len(h)} it, {h['max_change'].iloc[-1]:.2e}")(pd.read_csv(conv, sep="\t")))
    post = os.path.join(RES, "inference", f"{s}_noisy_or_posteriors.parquet")

    def posteriors():
        p = pd.read_parquet(post)
        g = p.drop_duplicates("Group_ID") if "Group_ID" in p else p
        return (f"proteins={len(p)}; groups={len(g)}; groups>=0.6={(g['Posterior_Probability'] >= 0.6).sum()}; "
                f"proteins>=0.6={(p['Posterior_Probability'] >= 0.6).sum()}")

    safe(s, "4 BP", "posteriors", post, posteriors)
    log = f"logs/inference/noisy_or_{s}.log"
    safe(s, "4 BP", "grouping (log)", log, lambda: grep_log(log, r"groups of indistinguishable|Converged|WARNING"))
    b = f"benchmarks/inference/noisy_or_{s}.tsv"
    safe(s, "4 BP", "BP runtime", b, lambda: bench(b))

    # 5  family calls and evaluation
    fc = os.path.join(RES, "inference", "family_calls.tsv")

    def families():
        f = pd.read_csv(fc, sep="\t")
        f = f[(f["Sample_ID"].astype(str) == s) & f["Family_Call"]]
        return f"{len(f)} called: " + "; ".join(f"{a} [{v if isinstance(v, str) and v else st}]"
                                                for a, v, st in zip(f["Family"], f["Variant_Call"], f["Variant_Status"]))

    safe(s, "5 calls", "CARD family calls", fc, families)
    ev = os.path.join(RES, "evaluation", "family_calls.tsv")
    safe(s, "5 calls", "evaluation rows (panel)", ev,
         lambda: pd.read_csv(ev, sep="\t").query("Sample_ID == @s").to_csv(sep=",", index=False).replace("\n", " || "))

pd.DataFrame(rows, columns=["sample", "stage", "metric", "value", "source"]).to_csv(sys.stdout, sep="\t", index=False)
