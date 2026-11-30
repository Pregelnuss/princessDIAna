#!/usr/bin/env python3
"""
AMR family calls outside the PCR panel of the original study, classified as acquired or chromosomal, with
an educated guess of their phenotypic relevance from the study's AST results (supplementary table S7).

Standalone, run after the pipeline from the repository root:

    python workflow/scripts/new_amr_calls.py \
        [--family-calls results/inference/family_calls.tsv] [--aro-index results/dbs/card/aro_index.tsv] \
        [--supplement resources/paper_table/1-s2.0-S1535947626000356-mmc1.xlsx] \
        [--config config/config.yaml] [--out results/evaluation/new_calls]

Outputs (in --out):
    new_calls.tsv          one row per isolate and called CARD family that is not a panel gene of the study:
                           evidence (posterior, peptides, variant), Origin + Origin_Evidence, the CARD drug
                           classes, the AST antibiotics they map to, AST_Guess + AST_Reasoning
    new_calls_by_drug.tsv  one row per isolate and tested antibiotic: AST result, the panel genes (PCR) that
                           explain a resistance, the new acquired and chromosomal calls that could, and a verdict
    new_calls_summary.tsv  number of calls per Origin x AST_Guess
    new_calls_families.tsv per new family and origin: isolates, species, candidate / no-phenotype calls
    new_calls.png          (a) calls per origin, stacked by AST guess, (b) the most frequent new families

As a Snakemake rule (new_amr_calls in visualize_amr.smk) the inputs come from the rule, the panel from
config evaluation: families, and the tables are part of the AMR and the final HTML report.

Which calls are "new". The study's 29 families (config: evaluation: families) are matched against the called
genes (Variant_Call, else Best_Isoform) with the same rule as the rest of the pipeline (gene name prefix or
CARD family phrase). A call whose gene is a panel gene is left out. A call in a CARD family that contains panel
genes, but with a non-panel gene (e.g. AAC(6')-Ii in E. faecium, OXA-51-like in A. baumannii, whose CARD
family "OXA" belongs to the panel family OXA), is kept and flagged In_Panel_Family = True.

Origin (acquired vs chromosomal), in this order, the first rule that applies decides:
  1. chromosomal        the gene is a known intrinsic gene of the genus (INTRINSIC below), or CARD's short
                        name carries the species prefix of the isolate's genus (e.g. Ecol_acrA in E. coli:
                        CARD models of chromosomal genes are named after their species)
  2. acquired           the gene belongs to a family that is typically on mobile elements (MOBILE below:
                        sul, dfr, tet, aminoglycoside-modifying enzymes, erm, mph, cat, floR, armA/rmt, ...).
                        Takes precedence over 3: UniProt reference proteomes include plasmids, so a copy in
                        the reference proteome does not make a mobile gene chromosomal
  3. likely chromosomal a protein of the species' reference proteome is a copy/homolog of the family
                        (Proteome_Homologs of family_calls.tsv), or the CARD mechanisms are only efflux,
                        reduced permeability or target alteration (CARD models these as chromosomal
                        pumps, porins and regulators; resistance needs overexpression or mutation)
  4. likely acquired    everything else (inactivating enzymes, target protection or replacement that the
                        reference proteome of the species does not encode)

AST educated guess (per call). S7 lists, per isolate, the antibiotics it is RESISTANT to. The tested panel is
not listed per isolate; following the methods of the study, Gram-negative isolates were tested with AMP,
FOX, CTX, CAZ, MEM, GEN, KAN, NAL, CIP and COL, and for staphylococci and enterococci the tested set is taken
as all antibiotics that appear as resistant in any isolate of the genus. A tested antibiotic that is not
listed counts as susceptible (an assumption: S7 does not give susceptible results explicitly). The CARD drug
classes of the called gene(s) are mapped to the tested antibiotics (DRUG_CLASS_TO_AST; "peptide antibiotic" only for
polymyxin/daptomycin pathway genes, PEPTIDE_TARGETS). The PCR genes of the isolate are mapped through their
functional group in S7 ("PCR Functional information": narrow/broad spectrum BLA, ESBL, carbapenemase,
aminoglycoside, quinolones, colistin, MRSA, VRE) and the antibiotics S13 assigns to it (beta-lactamase groups
cumulative), so that the known genes explain only what the study says they explain (TEM-1, a broad-spectrum
BLA, does not explain cefotaxime resistance; CARD would list cephalosporins for it).
  candidate              resistant to >= 1 mapped antibiotic that no PCR-confirmed gene of the isolate
                         explains: the new call is a possible explanation (strongest for acquired genes;
                         for chromosomal pumps/regulators it would need overexpression or mutation)
  consistent, explained  resistant, but the PCR-confirmed genes already explain it: the call agrees with the
                         phenotype but is not needed for it
  no phenotype           all mapped antibiotics tested and the isolate is susceptible: the protein is present
                         without resistance (intrinsic wild-type protein, low expression, narrow substrate
                         range, or a false call)
  not testable           none of the drug classes maps to a tested antibiotic (e.g. sulfonamides,
                         trimethoprim, phenicols, tetracycline in Gram-negatives)
Caveats are part of the reasoning: drug classes of beta-lactamases in CARD are broad (a narrow-spectrum
enzyme can be annotated with cephalosporins), and quinolone resistance is mostly caused by gyrA/parC
mutations that a presence call does not see, so an "unexplained" CIP/NAL resistance is weak support.
"""
import argparse
import os
import re
import sys
from pathlib import Path

import pandas as pd

###
### Knowledge tables (edit here)
###

# The supplement writes three isolates with hyphens where the raw files use underscores (as in evaluate_vs_paper.py)
SUPPLEMENT_ID_MAP = {"667-17": "667_17", "457-19-1": "457_19_1", "547-13": "547_13"}

# Antibiotics tested for Gram-negative isolates (methods of the study: broth microdilution, EUCAST v14.0)
GRAM_NEGATIVE_AST = ["AMP", "FOX", "CTX", "CAZ", "MEM", "GEN", "KAN", "NAL", "CIP", "COL"]
GRAM_POSITIVE_GENERA = {"Staphylococcus", "Enterococcus"}

# CARD drug class -> antibiotic abbreviations of S7/S13
DRUG_CLASS_TO_AST = {
    "penicillin beta-lactam": ["AMP", "BEN", "OXA", "OxaSu"],
    "cephalosporin": ["CTX", "CAZ", "FOX", "CXI"],
    "cephamycin": ["FOX", "CXI"],
    "carbapenem": ["MEM"],
    "aminoglycoside antibiotic": ["GEN", "KAN", "STR"],
    "fluoroquinolone antibiotic": ["CIP", "NAL", "MOX"],
    "peptide antibiotic": [],          # too broad (bleomycin, bacitracin, ...), see PEPTIDE_TARGETS
    "glycopeptide antibiotic": ["VAN", "TEI"],
    "macrolide antibiotic": ["ERY"],
    "lincosamide antibiotic": ["CLI"],
    "tetracycline antibiotic": ["TET"],
    "fusidane antibiotic": ["FUS"],
}

# CARD's "peptide antibiotic" covers colistin, daptomycin, bleomycin, bacitracin, ...; it is mapped to COL/DAP
# only for genes of the lipid A / membrane-charge pathways that polymyxin and daptomycin resistance act through
PEPTIDE_TARGETS = {
    "COL": ["MCR", "ept", "Pmr", "arn", "ArnT", "pho", "mgrB", "lpx", "crr", "bas", "Lps", "LptD"],
    "DAP": ["mprF", "lia", "cls", "dlt", "yyc", "wal", "rpo"],
}

# Known intrinsic (chromosomal, core-genome) resistance genes per genus; patterns as in the config
# (gene name prefix not followed by a digit, or a whole word/phrase of the CARD family)
INTRINSIC = {
    "Acinetobacter": ["ADC", "OXA-51-like", "ade", "abeM", "abeS", "amvA"],
    "Pseudomonas": ["PDC", "OXA-50-like", "Mex", "Opr", "APH(3')-IIb", "FosA", "catB7", "nalC", "nalD"],
    "Klebsiella": ["OKP", "LEN", "OXY", "oqxA", "oqxB", "FosA", "Kpn", "SHV-1", "SHV-11"],
    "Enterobacter": ["ACT", "MIR", "FosA", "oqxA", "oqxB"],
    "Citrobacter": ["CMY", "CFE"],
    "Escherichia": ["EC beta-lactamase", "acr", "mdt", "emr", "mar", "sox", "H-NS", "CRP", "evg", "bae",
                    "cpx", "TolC", "mdf", "kdpE", "msbA", "gadW", "gadX", "rob"],
    "Shigella": ["EC beta-lactamase", "acr", "mdt", "emr", "mar", "sox", "H-NS", "CRP", "evg", "bae",
                 "cpx", "TolC", "mdf", "kdpE", "msbA", "gadW", "gadX", "rob"],
    "Morganella": ["DHA"],
    "Proteus": [],
    "Enterococcus": ["AAC(6')-Ii", "msrC", "efmA", "eat", "liaF", "liaR", "liaS"],
    "Staphylococcus": ["norA", "norB", "norC", "mepA", "mepR", "mgrA", "arlR", "arlS", "LmrS", "sdrM",
                       "sepA", "tet(38)", "kdpD", "fosB"],
}
# CARD short-name prefixes of chromosomal homolog models -> genus (Ecol_acrA, Kpne_KpnF, Paer_..., Saur_...)
SPECIES_PREFIX = {"Ecol": "Escherichia", "Sfle": "Shigella", "Kpne": "Klebsiella", "Eclo": "Enterobacter",
                  "Paer": "Pseudomonas", "Abau": "Acinetobacter", "Saur": "Staphylococcus",
                  "Efae": "Enterococcus", "Efm": "Enterococcus", "Cfre": "Citrobacter", "Pmir": "Proteus"}

# Gene name prefixes of families that are typically carried on plasmids, transposons or integrons
MOBILE = ["sul", "dfrA", "dfrB", "dfrG", "dfrK", "tet(A)", "tet(B)", "tet(C)", "tet(D)", "tet(G)", "tet(K)",
          "tet(L)", "tet(M)", "tet(O)", "tet(S)", "APH(", "AAC(3)", "AAC(6')-Ib", "ANT(", "aad", "armA", "rmt",
          "npmA", "Erm", "erm", "mph", "msr(E)", "mef", "ere", "lnu", "vat", "vga", "cat", "cml", "floR",
          "arr", "qac", "ble", "fosA3", "fosA4", "fosA5", "QnrS", "QnrB", "QnrA", "aac(6')-Ib-cr", "oqxA2",
          "mcr", "msrE", "BRP(MBL)", "tmexC", "tmexD", "toprJ", "cfr", "optrA", "poxtA", "lsa(E)", "str", "SAT-"]

# Functional groups of the PCR genes (S7 "PCR Functional information") -> antibiotics, from S13. The
# beta-lactamase groups are cumulative (a carbapenemase also covers the ESBL, broad and narrow drugs), as the
# study ranks phenogroups by breadth. S13 lists DAP/FUS/ERY/CLI/TET under "MRSA"; for mecA/mecC the
# beta-lactams are what the gene explains, so MRSA is set to them here.
BLA_ORDER = ["Narrow spectrum BLA", "Broad spectrum BLA", "ESBL", "Carbapenemase"]
FUNCTION_OVERRIDE = {"MRSA": ["BEN", "OXA", "OxaSu", "CXI", "FOX", "AMP"]}

MOTIF_MECHANISMS = {"antibiotic efflux", "reduced permeability to antibiotic", "antibiotic target alteration"}


###
### Helpers
###

def matches(pattern, gene_name, gene_family=""):
    """Same rule as amr_plotting.matches: gene name prefix not followed by a digit, or a whole phrase of the family."""
    p = re.escape(pattern)
    if gene_name and re.match(rf"{p}(?![0-9])", str(gene_name), re.I):
        return True
    return bool(gene_family) and re.search(rf"(?<![A-Za-z0-9]){p}(?![A-Za-z0-9])", str(gene_family), re.I) is not None


def split(text, sep=";"):
    return [t.strip() for t in str(text).split(sep) if t.strip() and t.strip().lower() != "nan"]


def genes_of(row):
    """Called genes of a family call: the resolved variant(s), else the best isoform. '(+n)' suffixes removed."""
    text = row.get("Variant_Call") if isinstance(row.get("Variant_Call"), str) and row.get("Variant_Call").strip() \
        else row.get("Best_Isoform")
    return [re.sub(r"\s*\(\+\d+\)$", "", g) for g in split(text)]


def read_panel(config_path):
    """config: evaluation: families -> {family: [patterns]}. PyYAML if available, else a minimal parser."""
    try:
        import yaml
        return {str(k): [str(p) for p in v] for k, v in yaml.safe_load(open(config_path))["evaluation"]["families"].items()}
    except ImportError:
        panel, inside = {}, False
        for line in open(config_path):
            if re.match(r"^\s{2}families:\s*$", line):
                inside = True
                continue
            if inside:
                m = re.match(r"^\s{4}([^:#]+):\s*\[(.*)\]", line)
                if m:
                    panel[m.group(1).strip()] = [p.strip().strip("\"'") for p in m.group(2).split(",")]
                elif line.strip() and not line.startswith("    "):
                    break
        if not panel:
            sys.exit("could not read evaluation: families from the config (install pyyaml)")
        return panel


def gene_origin(g, family, gen, mechs, homologs):
    """(origin, evidence) of one called gene, rules 1-4 of the module docstring."""
    if any(matches(p, g, family) for p in INTRINSIC.get(gen, [])):
        return "chromosomal", f"{g}: known intrinsic gene of {gen}"
    if "_" in g and SPECIES_PREFIX.get(g.split("_")[0]) == gen:
        return "chromosomal", f"{g}: CARD model of a chromosomal {gen} gene"
    if any(g.lower().startswith(p.lower()) for p in MOBILE):
        why = f"{g}: typically mobile gene family"
        return "acquired", why + (f" (also in the reference proteome: {homologs}, possibly plasmid-encoded)" if homologs else "")
    if homologs:
        return "likely chromosomal", f"{g}: copy/homolog in the reference proteome ({homologs})"
    if mechs and set(mechs) <= MOTIF_MECHANISMS:
        return "likely chromosomal", f"{g}: mechanism only {', '.join(mechs)} (pumps, porins, regulators)"
    return "likely acquired", f"{g}: {', '.join(mechs) or 'unknown mechanism'}, not encoded in the reference proteome"


def genus(species):
    return str(species).split()[0] if str(species).strip() else ""


###
### Main
###

def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--family-calls", default="results/inference/family_calls.tsv")
    p.add_argument("--aro-index", default="results/dbs/card/aro_index.tsv")
    p.add_argument("--supplement", default="resources/paper_table/1-s2.0-S1535947626000356-mmc1.xlsx")
    p.add_argument("--config", default="config/config.yaml")
    p.add_argument("--out", default="results/evaluation/new_calls")
    return p.parse_args()


def main(a, panel):
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    panel_patterns = [p for ps in panel.values() for p in ps]

    # CARD: short name -> drug classes, mechanisms, family
    aro = pd.read_csv(a.aro_index, sep="\t", dtype=str).fillna("")
    card = {}
    for _, r in aro.iterrows():
        for name in {r["CARD Short Name"], r["ARO Name"], r["Model Name"]}:
            if name:
                card.setdefault(name, r)
    family_classes = (aro.assign(F=aro["AMR Gene Family"].str.split(";")).explode("F")
                         .assign(F=lambda d: d["F"].str.strip()).groupby("F")
                         .agg(classes=("Drug Class", lambda s: sorted({c for x in s for c in split(x)})),
                              mechs=("Resistance Mechanism", lambda s: sorted({c for x in s for c in split(x)}))))

    def classes_of(genes, family):
        rows = [card[g] for g in genes if g in card]
        if rows:
            return (sorted({c for r in rows for c in split(r["Drug Class"])}),
                    sorted({m for r in rows for m in split(r["Resistance Mechanism"])}), True)
        if family in family_classes.index:
            f = family_classes.loc[family]
            return f["classes"], f["mechs"], False
        return [], [], False

    # AST (S7): resistant antibiotics and PCR variants per isolate
    s7 = pd.read_excel(a.supplement, sheet_name="S7", dtype=str)
    s13 = pd.read_excel(a.supplement, sheet_name="S13", dtype=str)
    abbrev = {str(x).strip() for x in s13["Abbreviations"]}
    full = {str(n).strip().lower(): str(ab).strip() for ab, n in zip(s13["Abbreviations"], s13["Antibiotic"])}
    s7["ID"] = s7["ID"].str.strip().replace(SUPPLEMENT_ID_MAP)
    res_col = [c for c in s7.columns if c.startswith("Resistances")][0]

    def parse_resistances(text):
        found = set()
        for tok in re.split(r"[;,]", str(text)):
            tok = tok.strip()
            m = re.match(r"^([A-Za-z]+)", tok)
            if m and m.group(1) in abbrev:
                found.add(m.group(1))
            elif tok.lower() in full:
                found.add(full[tok.lower()])
            elif tok.split(" ")[0].lower() in full:
                found.add(full[tok.split(" ")[0].lower()])
        return found

    resistant = s7.groupby("ID")[res_col].agg(lambda s: set().union(*(parse_resistances(x) for x in s)))
    # PCR genes of each isolate with their functional group
    s13_class = {}
    for ab, cl in zip(s13["Abbreviations"], s13["Class"]):
        s13_class.setdefault(str(cl).strip(), []).append(str(ab).strip())
    function_ast = {cl: abs_ for cl, abs_ in s13_class.items()}
    for i, cl in enumerate(BLA_ORDER):
        function_ast[cl] = sorted({ab for c in BLA_ORDER[: i + 1] for ab in s13_class.get(c, [])})
    function_ast.update(FUNCTION_OVERRIDE)
    pcr = s7["PCR sequence variant"].fillna(s7["PCR AMR gene family"]).astype(str).str.strip()
    func = s7["PCR Functional information"].fillna("").astype(str).str.strip()
    pcr_variants = {}
    for i, v, f in zip(s7["ID"], pcr, func):
        if v and v.lower() != "nan":
            pcr_variants.setdefault(i, {})[v] = f
    s7_genus = s7.groupby("ID")["Sample Genus"].first().str.strip()

    tested_by_genus = {}
    for g, ids in s7_genus.groupby(s7_genus):
        tested_by_genus[g] = (set(GRAM_NEGATIVE_AST) if g not in GRAM_POSITIVE_GENERA
                              else set().union(*(resistant.get(i, set()) for i in ids.index)))

    def ast_of(classes, genes=()):
        abs_ = {ab for c in classes for ab in DRUG_CLASS_TO_AST.get(c, [])}
        if "peptide antibiotic" in classes:
            abs_ |= {ab for ab, pats in PEPTIDE_TARGETS.items()
                     if any(g.lower().startswith(p.lower()) for g in genes for p in pats)}
        return sorted(abs_)

    def pcr_explains(sample):
        """AST antibiotics covered by the PCR-confirmed variants of the isolate: their functional group in S7
        (mapped with S13), else the CARD drug classes of the variant or of its panel family."""
        cover, used = set(), []
        for v, f in pcr_variants.get(sample, {}).items():
            r = card.get(v)
            if f in function_ast:
                ab = set(function_ast[f])
                cover |= ab
                used.append(f"{v} [{f}] ({','.join(sorted(ab))})")
                continue
            if r is None:   # e.g. "TEM", "CTX-M", "AAC(6)": union over the CARD genes of the panel family
                fam = next((pats for k, pats in panel.items() if k.lower() == v.lower() or matches(k, v)), [v])
                rows = aro[aro.apply(lambda x: any(matches(p, x["CARD Short Name"], x["AMR Gene Family"]) for p in fam), axis=1)]
                cls = {c for x in rows["Drug Class"] for c in split(x)}
            else:
                cls = set(split(r["Drug Class"]))
            ab = set(ast_of(cls))
            cover |= ab
            used.append(f"{v} ({','.join(sorted(ab)) or '-'})")
        return cover, used

    # family calls -> new calls
    fc = pd.read_csv(a.family_calls, sep="\t", dtype={"Sample_ID": str})
    run_samples = sorted(set(fc["Sample_ID"]))      # every sample of the run, called or not
    if "Family_Call" in fc.columns:
        fc = fc[fc["Family_Call"].astype(str).str.lower() == "true"]
    else:
        print("[new_amr_calls] no Family_Call column: every row counts as called", file=sys.stderr)

    rows = []
    for _, r in fc.iterrows():
        genes = genes_of(r)
        if any(matches(p, g) for g in genes for p in panel_patterns):
            continue                                  # a panel gene of the study: evaluated elsewhere
        family, sample, gen = r["Family"], r["Sample_ID"], genus(r.get("Species", ""))
        in_panel_family = any(matches(p, "", family) for p in panel_patterns)
        classes, mechs, from_gene = classes_of(genes, family)

        # origin, per called gene; a call with genes of different origin is "mixed"
        homologs = str(r.get("Proteome_Homologs", "")) if pd.notna(r.get("Proteome_Homologs")) else ""
        per_gene = [gene_origin(g, family, gen, mechs, homologs) for g in genes] or \
            [gene_origin(family, family, gen, mechs, homologs)]
        kinds = {o for o, _ in per_gene}
        if len(kinds) == 1:
            origin = kinds.pop()
        elif all("chromosomal" in k for k in kinds):
            origin = "likely chromosomal" if "likely chromosomal" in kinds else "chromosomal"
        elif all("acquired" in k for k in kinds):
            origin = "likely acquired" if "likely acquired" in kinds else "acquired"
        else:
            origin = "mixed"
        why = "; ".join(w for _, w in per_gene)

        # AST educated guess
        mapped = ast_of(classes, genes)
        tested = tested_by_genus.get(gen, set(GRAM_NEGATIVE_AST))
        mapped_tested = [ab for ab in mapped if ab in tested]
        in_s7 = sample in resistant.index
        res = resistant.get(sample, set())
        r_hit = [ab for ab in mapped_tested if ab in res]
        s_hit = [ab for ab in mapped_tested if ab not in res]
        cover, used = pcr_explains(sample)
        unexplained = [ab for ab in r_hit if ab not in cover]
        cls_txt = "; ".join(classes) + ("" if from_gene else " (family-level)")
        if not in_s7:
            guess, reason = "no AST", "isolate not in S7"
        elif not mapped_tested:
            guess = "not testable"
            reason = f"CARD classes ({cls_txt or 'none'}) map to no antibiotic tested for {gen}"
        elif unexplained:
            guess = "candidate"
            reason = (f"resistant to {','.join(unexplained)}, not explained by the PCR genes "
                      f"[{'; '.join(used) or 'none'}]")
            if "chromosomal" in origin:
                reason += "; chromosomal: would need overexpression or mutation to cause it"
            if set(unexplained) <= {"CIP", "NAL", "MOX"}:
                reason += "; quinolone resistance is usually gyrA/parC mutation, weak support"
        elif r_hit:
            guess = "consistent, explained"
            reason = f"resistant to {','.join(r_hit)}, already explained by PCR genes [{'; '.join(used)}]"
        else:
            guess = "no phenotype"
            reason = f"susceptible (assumed) to {','.join(s_hit)}: present without resistance"
            if "chromosomal" in origin:
                reason += " (expected for a wild-type intrinsic protein)"
        if r_hit and s_hit and guess != "no phenotype":
            reason += f"; susceptible to {','.join(s_hit)}"
        if any(c in classes for c in ("cephalosporin", "carbapenem")) and "inactivation" in " ".join(mechs):
            reason += "; beta-lactamase classes in CARD are broad, spectrum not variant-specific"

        rows.append({
            "Sample_ID": sample, "Species": r.get("Species", ""), "Family": family,
            "Called_Genes": "; ".join(genes), "Variant_Status": r.get("Variant_Status", ""),
            "Family_Posterior": r.get("Family_Posterior"), "Coherent_Peptides": r.get("Coherent_Peptides"),
            "In_Panel_Family": in_panel_family, "Origin": origin, "Origin_Evidence": why,
            "Mechanism": "; ".join(mechs), "Drug_Classes": "; ".join(classes),
            "AST_Mapped": ",".join(mapped_tested), "AST_Resistant": ",".join(r_hit),
            "AST_Unexplained_By_PCR": ",".join(unexplained), "AST_Guess": guess, "AST_Reasoning": reason,
        })

    calls = pd.DataFrame(rows, columns=CALL_COLUMNS)
    calls.to_csv(out / "new_calls.tsv", sep="\t", index=False)

    # isolate x antibiotic view
    by_drug = []
    species_of = dict(zip(fc["Sample_ID"], fc.get("Species", pd.Series("", index=fc.index))))
    for sample in run_samples:
        if sample not in resistant.index:
            continue                                  # no AST for this isolate
        gen = s7_genus.get(sample) or genus(species_of.get(sample, ""))
        res = resistant.get(sample, set())
        cover, used = pcr_explains(sample)
        sub = calls[calls["Sample_ID"] == sample] if len(calls) else calls
        for ab in sorted(tested_by_genus.get(gen, set(GRAM_NEGATIVE_AST))):
            hits = sub[sub["AST_Mapped"].str.split(",").apply(lambda x: ab in x)] if len(sub) else sub
            acq = hits[hits["Origin"].str.contains("acquired")]["Called_Genes"].tolist() if len(hits) else []
            chrom = hits[hits["Origin"].str.contains("chromosomal")]["Called_Genes"].tolist() if len(hits) else []
            if ab in res:
                verdict = ("explained by PCR genes" if ab in cover else
                           "explained only by new acquired call(s)" if acq else
                           "only chromosomal candidates" if chrom else "unexplained")
            else:
                verdict = "susceptible (assumed)" + ("; new call(s) without phenotype" if acq or chrom else "")
            by_drug.append({"Sample_ID": sample, "Genus": gen, "Antibiotic": ab,
                            "AST": "R" if ab in res else "S (assumed)",
                            "PCR_Genes_Covering": "; ".join(u for u in used if ab in u),
                            "New_Acquired_Calls": " | ".join(acq), "New_Chromosomal_Calls": " | ".join(chrom),
                            "Verdict": verdict})
    pd.DataFrame(by_drug).to_csv(out / "new_calls_by_drug.tsv", sep="\t", index=False)

    # summaries
    cross = (calls.groupby(["Origin", "AST_Guess"]).size().rename("Calls").reset_index()
             if len(calls) else pd.DataFrame(columns=["Origin", "AST_Guess", "Calls"]))
    cross.to_csv(out / "new_calls_summary.tsv", sep="\t", index=False)
    fam = (calls.groupby(["Family", "Origin"])
                .agg(Isolates=("Sample_ID", "nunique"),
                     Species=("Species", lambda x: "; ".join(sorted(set(x)))),
                     Candidate=("AST_Guess", lambda x: int((x == "candidate").sum())),
                     No_Phenotype=("AST_Guess", lambda x: int((x == "no phenotype").sum())))
                .reset_index().sort_values(["Isolates", "Family"], ascending=[False, True])
           if len(calls) else pd.DataFrame(columns=["Family", "Origin", "Isolates", "Species", "Candidate", "No_Phenotype"]))
    fam.to_csv(out / "new_calls_families.tsv", sep="\t", index=False)
    plot(calls, fam, out / "new_calls.png")
    print(f"{len(calls)} new calls in {calls['Sample_ID'].nunique()} isolates -> {out}")
    if len(calls):
        print(cross.pivot(index="Origin", columns="AST_Guess", values="Calls").fillna(0).astype(int).to_string())


ORIGINS = ["acquired", "likely acquired", "mixed", "likely chromosomal", "chromosomal"]
GUESSES = ["candidate", "consistent, explained", "no phenotype", "not testable", "no AST"]
GUESS_COLOURS = {"candidate": "#c0392b", "consistent, explained": "#2e86c1", "no phenotype": "#95a5a6",
                 "not testable": "#d5dbdb", "no AST": "#f2f3f4"}
ORIGIN_COLOURS = {"acquired": "#7d3c98", "likely acquired": "#bb8fce", "mixed": "#f5b041",
                  "likely chromosomal": "#76d7c4", "chromosomal": "#148f77"}


def plot(calls, fam, path, top=25):
    """(a) calls per origin stacked by AST guess, (b) the most frequent new families stacked by origin."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, max(5, 0.28 * min(top, max(len(fam), 1)) + 2)),
                                   gridspec_kw={"width_ratios": [1, 1.6]})
    if not len(calls):
        for ax in (ax1, ax2):
            ax.text(0.5, 0.5, "no new calls", ha="center", va="center")
            ax.axis("off")
    else:
        cross = calls.groupby(["Origin", "AST_Guess"]).size().unstack(fill_value=0)
        cross = cross.reindex(index=[o for o in ORIGINS if o in cross.index],
                              columns=[g for g in GUESSES if g in cross.columns])
        left = pd.Series(0, index=cross.index)
        for g in cross.columns:
            ax1.barh(cross.index, cross[g], left=left, color=GUESS_COLOURS[g], label=g, edgecolor="white")
            left += cross[g]
        ax1.invert_yaxis()
        ax1.set_xlabel("New family calls (isolate x family)")
        ax1.set_title("(a) Origin and AST guess")
        ax1.legend(title="AST guess (S7)", fontsize=8, loc="lower right")

        per = fam.pivot_table(index="Family", columns="Origin", values="Isolates", aggfunc="sum", fill_value=0)
        per = per.loc[per.sum(axis=1).sort_values(ascending=False).index[:top]]
        per = per[[o for o in ORIGINS if o in per.columns]]
        left = pd.Series(0, index=per.index)
        labels = [f[:60] + ("…" if len(f) > 60 else "") for f in per.index]
        for o in per.columns:
            ax2.barh(labels, per[o], left=left.values, color=ORIGIN_COLOURS[o], label=o, edgecolor="white")
            left += per[o]
        ax2.invert_yaxis()
        ax2.tick_params(axis="y", labelsize=8)
        ax2.set_xlabel("Isolates")
        ax2.set_title(f"(b) Most frequent new CARD families (top {min(top, len(per))})")
        ax2.legend(title="Origin", fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


CALL_COLUMNS = ["Sample_ID", "Species", "Family", "Called_Genes", "Variant_Status", "Family_Posterior",
                "Coherent_Peptides", "In_Panel_Family", "Origin", "Origin_Evidence", "Mechanism", "Drug_Classes",
                "AST_Mapped", "AST_Resistant", "AST_Unexplained_By_PCR", "AST_Guess", "AST_Reasoning"]


if "snakemake" in globals():                       # rule new_amr_calls (visualize_amr.smk)
    from types import SimpleNamespace
    sys.stderr = sys.stdout = open(snakemake.log[0], "w")
    main(SimpleNamespace(family_calls=snakemake.input.family_calls, aro_index=snakemake.input.aro_index,
                         supplement=snakemake.input.supplement, out=os.path.dirname(snakemake.output.calls)),
         {str(k): [str(x) for x in v] for k, v in snakemake.params.families.items()})
elif __name__ == "__main__":
    args = parse_args()
    main(args, read_panel(args.config))
