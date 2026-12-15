#!/usr/bin/env python3
"""
AMR family calls outside the PCR panel of the original study, with their origin (chromosomal or not) and an
educated guess of their phenotypic relevance from the study's AST results (supplementary table S7).

Only two kinds of information are used: the results of this pipeline and CARD. There are no curated gene
lists in this script.
  CARD     aro_index.tsv           gene -> ARO accession, AMR gene family, drug classes, mechanism
           aro.obo                 Antibiotic Resistance Ontology: gene / gene family / gene cluster ->
                                   antibiotics and drug classes it confers resistance to
                                   (confers_resistance_to_antibiotic, confers_resistance_to_drug_class);
                                   antibiotic -> its classes (is_a)
           shortname_pathogens.tsv CARD's species abbreviations used in CARD model names (Ecol = E. coli)
  pipeline inference/family_calls.tsv  family calls, called genes, Proteome_Homologs (proteome proteins
                                   that are copies of the family: >= 3 peptides, >= 80 % shared)
  study    table S7 (AST: antibiotics each isolate is resistant to; PCR-confirmed genes), table S13
           (antibiotic abbreviations -> names), config evaluation: families (the 29 panel families)

Standalone, from the repository root:
    python workflow/scripts/new_amr_calls.py [--family-calls results/inference/family_calls.tsv] \
        [--aro-index results/dbs/card/aro_index.tsv] [--aro-obo results/dbs/card/aro.obo] \
        [--pathogens results/dbs/card/shortname_pathogens.tsv] \
        [--supplement resources/paper_table/1-s2.0-S1535947626000356-mmc1.xlsx] \
        [--config config/config.yaml] [--out results/evaluation/new_calls]
As a Snakemake rule: new_amr_calls in visualize_amr.smk (part of the AMR and the final report).

Outputs (in --out):
    new_calls.tsv          one row per isolate and called CARD family whose gene is not a panel gene
    new_calls_by_drug.tsv  one row per isolate and tested antibiotic: AST result and what explains it
    new_calls_summary.tsv  number of calls per Origin x AST_Guess
    new_calls_families.tsv per new family and origin: isolates, species, candidate / no-phenotype calls
    new_calls.png          (a) calls per origin, stacked by AST guess, (b) the most frequent new families

New calls: a call whose called gene (resolved variant, else best isoform) matches a panel pattern is left
out; a call in a CARD family that contains panel genes but with another gene is kept (In_Panel_Family).

Origin, per called gene (the first rule that applies):
  1. chromosomal        CARD names its model after a species of the isolate's genus: the prefix of the
                        CARD short name is a CARD pathogen abbreviation (shortname_pathogens.tsv) of that
                        genus, e.g. Ecol_acrA in an E. coli isolate. CARD uses these names for chromosomal
                        genes of a species.
  2. likely chromosomal CARD names the model after a species of another genus (e.g. Kpne_OmpK37 in an
                        E. coli isolate: a chromosomal gene of a related species), or the species' reference
                        proteome contains a copy of the family (Proteome_Homologs of the family call)
  3. likely acquired    neither: not encoded in the species' reference proteome
  A call whose genes have different origins is "mixed". There is no "acquired" without "likely": neither
  CARD's homolog models nor the pipeline say whether a gene is on a mobile element.

Gene -> tested antibiotic (CARD ontology). The antibiotics CARD lists for the gene, its gene family and the
gene cluster it is part of (is_a / part_of upwards) cover a tested antibiotic T when
  - it is T, or a form of T (colistin A is_a colistin, gentamicin C is_a gentamicin), or
  - it shares a direct parent with T that is not itself one of CARD's drug classes, and a drug class
    with T (siblings in a CARD sub-class: methicillin ~ oxacillin, "beta-lactamase resistant penicillin"; ceftazidime ~ cefotaxime,
    "third-generation cephalosporin"; but cefazolin, a first-generation cephalosporin, not ~ cefotaxime).
If CARD lists no antibiotic of T's drug class for the gene, the drug class decides: the gene covers T when
its CARD drug classes (aro_index and confers_resistance_to_drug_class) contain T's drug class. Every mapping
is written out (AST_Mapping) with the CARD term it rests on.

AST guess per call. S7 lists the antibiotics each isolate is RESISTANT to. The tested antibiotics of a genus
are taken from the data: every antibiotic that S7 lists as resistant for any isolate of the genus; a tested
antibiotic not listed for an isolate counts as susceptible (an assumption: S7 has no susceptible results).
The PCR-confirmed genes of the isolate (S7) are mapped with the same CARD rules.
  candidate              resistant to >= 1 covered antibiotic that no PCR-confirmed gene covers
  consistent, explained  resistant, but the PCR genes cover it as well
  no phenotype           all covered antibiotics are tested and the isolate is (assumed) susceptible
  not testable           the gene covers no tested antibiotic
"""
import argparse
import os
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

# The supplement writes three isolates with hyphens where the raw files use underscores (as in evaluate_vs_paper.py)
SUPPLEMENT_ID_MAP = {"667-17": "667_17", "457-19-1": "457_19_1", "547-13": "547_13"}

CALL_COLUMNS = ["Sample_ID", "Species", "Family", "Called_Genes", "Variant_Status", "Family_Posterior",
                "Coherent_Peptides", "In_Panel_Family", "Origin", "Origin_Evidence", "Mechanism", "Drug_Classes",
                "AST_Mapped", "AST_Mapping", "AST_Resistant", "AST_Unexplained_By_PCR", "AST_Guess",
                "AST_Reasoning"]
ORIGINS = ["likely acquired", "mixed", "likely chromosomal", "chromosomal"]
GUESSES = ["candidate", "consistent, explained", "no phenotype", "not testable", "no AST"]
GUESS_COLOURS = {"candidate": "#E69F00", "consistent, explained": "#0072B2", "no phenotype": "#999999",
                 "not testable": "#d5dbdb", "no AST": "#f2f3f4"}
ORIGIN_COLOURS = {"likely acquired": "#0072B2", "mixed": "#56B4E9", "likely chromosomal": "#999999",
                  "chromosomal": "#444444"}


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
    v = row.get("Variant_Call")
    text = v if isinstance(v, str) and v.strip() else row.get("Best_Isoform")
    return [re.sub(r"\s*\(\+\d+\)$", "", g) for g in split(text)]


def genus(species):
    return str(species).split()[0] if str(species).strip() else ""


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


###
### CARD ontology
###

class Aro:
    """The parts of CARD's aro.obo that are needed: names, is_a, part_of and the resistance relations."""

    def __init__(self, obo_path, drug_class_names):
        self.terms, cur = {}, None
        for line in open(obo_path):
            line = line.rstrip("\n")
            if line == "[Term]":
                cur = {"name": "", "syn": [], "is_a": [], "part_of": [], "ab": [], "dc": []}
                continue
            if cur is None:
                continue
            if line.startswith("id: "):
                self.terms[line[4:]] = cur
            elif line.startswith("name: "):
                cur["name"] = line[6:]
            elif line.startswith("synonym: ") and '"' in line:
                cur["syn"].append(line.split('"')[1])
            elif line.startswith("is_a: "):
                cur["is_a"].append(line[6:].split(" !")[0])
            elif line.startswith("relationship: "):
                kind, target = line[14:].split(" ")[:2]
                key = {"part_of": "part_of", "confers_resistance_to_antibiotic": "ab",
                       "confers_resistance_to_drug_class": "dc"}.get(kind)
                if key:
                    cur[key].append(target)
            elif line == "":
                cur = None
        self.by_name = {}
        for tid, t in self.terms.items():
            for n in [t["name"]] + t["syn"]:
                if n:
                    self.by_name.setdefault(n.lower(), tid)
        self.class_ids = {self.by_name[c.lower()] for c in drug_class_names if c.lower() in self.by_name}
        self._anc = {}

    def name(self, tid):
        return self.terms.get(tid, {}).get("name", tid)

    def ancestors(self, tid):
        """All is_a ancestors."""
        if tid not in self._anc:
            seen, todo = set(), list(self.terms.get(tid, {}).get("is_a", []))
            while todo:
                p = todo.pop()
                if p not in seen:
                    seen.add(p)
                    todo += self.terms.get(p, {}).get("is_a", [])
            self._anc[tid] = seen
        return self._anc[tid]

    def lineage(self, tid):
        """The term, its gene family (is_a) and gene clusters (part_of), upwards."""
        seen, todo = set(), [tid]
        while todo:
            t = todo.pop()
            if t in seen or t not in self.terms:
                continue
            seen.add(t)
            todo += self.terms[t]["is_a"] + self.terms[t]["part_of"]
        return seen

    def drug_classes(self, tid):
        """CARD drug classes of an antibiotic (its is_a ancestors that are drug classes)."""
        return (self.ancestors(tid) | {tid}) & self.class_ids

    def resolve_antibiotic(self, name):
        """Antibiotic name (S13) -> ARO ids; combinations ("Oxacillin-sulbactam") -> their components."""
        ids = []
        for part in re.split(r"[-/+]", name):
            part = part.strip().lower()
            if not part:
                continue
            tid = self.by_name.get(part) or next(
                (t for n, t in sorted(self.by_name.items()) if n.startswith(part + " ")), None)  # kanamycin -> kanamycin A
            if tid:
                ids.append(tid)
        return ids

    def gene_profile(self, tid, extra_classes=()):
        """(antibiotic ids, drug class ids) CARD gives for a gene term, its family and its clusters."""
        abs_, dcs = set(), set()
        for t in self.lineage(tid):
            abs_ |= set(self.terms[t]["ab"])
            dcs |= set(self.terms[t]["dc"])
        dcs |= {self.by_name[c.lower()] for c in extra_classes if c.lower() in self.by_name}
        return abs_, dcs & self.class_ids

    def covers(self, profile, tested_ids):
        """Evidence string if the gene profile covers the tested antibiotic (any of its component ids), else None."""
        abs_, dcs = profile
        for tested in tested_ids:
            t_parents = set(self.terms.get(tested, {}).get("is_a", []))
            for a in abs_:
                if a == tested or tested in self.ancestors(a):
                    return f"CARD lists {self.name(a)}"
                # siblings in a CARD sub-class of the same drug class (not e.g. "antibiotic mixture")
                shared = (set(self.terms.get(a, {}).get("is_a", [])) & t_parents) - self.class_ids
                if shared and self.drug_classes(a) & self.drug_classes(tested):
                    return f"CARD lists {self.name(a)} ({self.name(next(iter(shared)))})"
            t_classes = self.drug_classes(tested)
            listed_same_class = any(self.drug_classes(a) & t_classes for a in abs_)
            if not listed_same_class and dcs & t_classes:
                return f"CARD drug class {self.name(next(iter(dcs & t_classes)))}"
        return None


###
### Main
###

def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--family-calls", default="results/inference/family_calls.tsv")
    p.add_argument("--aro-index", default="results/dbs/card/aro_index.tsv")
    p.add_argument("--aro-obo", default="results/dbs/card/aro.obo")
    p.add_argument("--pathogens", default="results/dbs/card/shortname_pathogens.tsv")
    p.add_argument("--supplement", default="resources/paper_table/1-s2.0-S1535947626000356-mmc1.xlsx")
    p.add_argument("--config", default="config/config.yaml")
    p.add_argument("--out", default="results/evaluation/new_calls")
    return p.parse_args()


def main(a, panel):
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    panel_patterns = [p for ps in panel.values() for p in ps]

    # CARD: aro_index (gene names -> ARO accession and annotation), ontology, pathogen abbreviations
    aro_index = pd.read_csv(a.aro_index, sep="\t", dtype=str).fillna("")
    drug_class_names = {c for x in aro_index["Drug Class"] for c in split(x)}
    aro = Aro(a.aro_obo, drug_class_names)
    gene_row = {}
    for _, r in aro_index.iterrows():
        for n in (r["CARD Short Name"], r["ARO Name"], r["Model Name"]):
            if n:
                gene_row.setdefault(n.lower(), r)
    pathogens = pd.read_csv(a.pathogens, sep="\t", dtype=str).dropna()
    prefix_species = dict(zip(pathogens.iloc[:, 0].str.strip(), pathogens.iloc[:, 1].str.strip()))

    def gene_term(name):
        """CARD gene name (or a PCR variant name) -> (ARO id, aro_index row or None)."""
        n = str(name).strip()
        for cand in (n, n.replace("(6)", "(6')").replace("-lb", "-Ib")):   # spelling in S7: AAC(6)-lb-cr
            r = gene_row.get(cand.lower())
            if r is not None:
                return r["ARO Accession"], r
            tid = aro.by_name.get(cand.lower())
            if tid:
                return tid, None
        return None, None

    def family_term(panel_family):
        """Panel family (e.g. TEM, QNR) -> the CARD gene family term most of its CARD genes belong to."""
        pats = next((v for k, v in panel.items() if k.lower() == str(panel_family).lower()), [panel_family])
        rows = aro_index[aro_index.apply(lambda x: any(matches(p, x["CARD Short Name"], x["AMR Gene Family"])
                                                       for p in pats), axis=1)]
        fams = Counter(f for x in rows["AMR Gene Family"] for f in split(x))
        for fam, _ in fams.most_common():
            if fam.lower() in aro.by_name:
                return aro.by_name[fam.lower()], fam
        return None, None

    def profile_of(name, family_hint=None):
        tid, row = gene_term(name)
        label = name
        if tid is None and family_hint:
            tid, fam = family_term(family_hint)
            label = f"{name} [CARD family {fam}]" if fam else name
        if tid is None:
            return None, label
        return aro.gene_profile(tid, split(row["Drug Class"]) if row is not None else ()), label

    # AST (S7) and antibiotic names (S13)
    s7 = pd.read_excel(a.supplement, sheet_name="S7", dtype=str)
    s13 = pd.read_excel(a.supplement, sheet_name="S13", dtype=str)
    abbrev_name = {str(ab).strip(): str(n).strip() for ab, n in zip(s13["Abbreviations"], s13["Antibiotic"])}
    full = {n.lower(): ab for ab, n in abbrev_name.items()}
    antibiotic_ids = {ab: aro.resolve_antibiotic(n) for ab, n in abbrev_name.items()}
    unresolved = [ab for ab, ids in antibiotic_ids.items() if not ids]
    if unresolved:
        print(f"[new_amr_calls] antibiotics not found in the CARD ontology (never covered): {unresolved}")
    s7["ID"] = s7["ID"].str.strip().replace(SUPPLEMENT_ID_MAP)
    res_col = [c for c in s7.columns if c.startswith("Resistances")][0]

    def parse_resistances(text):
        found = set()
        for tok in re.split(r"[;,]", str(text)):
            tok = tok.strip()
            m = re.match(r"^([A-Za-z]+)", tok)
            if m and m.group(1) in abbrev_name:
                found.add(m.group(1))
            elif tok.lower() in full:
                found.add(full[tok.lower()])
            elif tok.split(" ")[0].lower() in full:
                found.add(full[tok.split(" ")[0].lower()])
        return found

    resistant = s7.groupby("ID")[res_col].agg(lambda s: set().union(*(parse_resistances(x) for x in s)))
    s7_genus = s7.groupby("ID")["Sample Genus"].first().str.strip()
    # tested antibiotics per genus: every antibiotic resistant in any isolate of the genus (from the data)
    tested_by_genus = {g: set().union(*(resistant.get(i, set()) for i in ids.index))
                       for g, ids in s7_genus.groupby(s7_genus)}

    # PCR genes per isolate and what they cover (same CARD rules)
    pcr = {}
    for i, v, f in zip(s7["ID"], s7["PCR sequence variant"], s7["PCR AMR gene family"]):
        name = str(v).strip() if str(v).strip().lower() not in ("", "nan") else str(f).strip()
        if name and name.lower() != "nan":
            pcr.setdefault(i, {})[name] = str(f).strip()
    pcr_cover_cache = {}

    def pcr_explains(sample, tested):
        cover, used = set(), []
        for name, fam in pcr.get(sample, {}).items():
            key = (name, fam)
            if key not in pcr_cover_cache:
                prof, label = profile_of(name, fam)
                pcr_cover_cache[key] = (label, {ab for ab, ids in antibiotic_ids.items()
                                                if prof is not None and aro.covers(prof, ids)})
            label, abs_ = pcr_cover_cache[key]
            here = abs_ & tested
            cover |= here
            used.append(f"{label} ({','.join(sorted(here)) or '-'})")
        return cover, used

    # family calls -> new calls
    fc = pd.read_csv(a.family_calls, sep="\t", dtype={"Sample_ID": str})
    run_samples = sorted(set(fc["Sample_ID"]))
    species_of = dict(zip(fc["Sample_ID"], fc["Species"] if "Species" in fc else [""] * len(fc)))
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
        homologs = str(r.get("Proteome_Homologs", "")) if pd.notna(r.get("Proteome_Homologs")) else ""

        # origin per gene
        per_gene = []
        for g in genes or [family]:
            prefix = g.split("_")[0] if "_" in g else ""
            if prefix in prefix_species and genus(prefix_species[prefix]) == gen:
                per_gene.append(("chromosomal", f"{g}: CARD model of {prefix_species[prefix]} ({prefix}, CARD pathogen abbreviation)"))
            elif prefix in prefix_species:
                per_gene.append(("likely chromosomal", f"{g}: CARD model of a chromosomal gene of another species "
                                                       f"({prefix_species[prefix]})"))
            elif homologs:
                per_gene.append(("likely chromosomal", f"{g}: copy in the reference proteome ({homologs})"))
            else:
                per_gene.append(("likely acquired", f"{g}: not encoded in the reference proteome of the species"))
        kinds = {o for o, _ in per_gene}
        origin = kinds.pop() if len(kinds) == 1 else (
            "likely chromosomal" if kinds <= {"chromosomal", "likely chromosomal"} else "mixed")
        why = "; ".join(w for _, w in per_gene)

        # CARD annotation and the tested antibiotics the genes cover
        card_rows = [gene_row.get(g.lower()) for g in genes]
        classes = sorted({c for x in card_rows if x is not None for c in split(x["Drug Class"])})
        mechs = sorted({m for x in card_rows if x is not None for m in split(x["Resistance Mechanism"])})
        tested = tested_by_genus.get(s7_genus.get(sample, gen), set())
        mapping = {}
        for g in genes:
            prof, _ = profile_of(g)
            if prof is None:
                continue
            for ab in sorted(tested):
                if ab not in mapping:
                    ev = aro.covers(prof, antibiotic_ids.get(ab, []))
                    if ev:
                        mapping[ab] = f"{ab}: {ev} ({g})"
        mapped = sorted(mapping)
        in_s7 = sample in resistant.index
        res = resistant.get(sample, set())
        r_hit = [ab for ab in mapped if ab in res]
        s_hit = [ab for ab in mapped if ab not in res]
        cover, used = pcr_explains(sample, tested)
        unexplained = [ab for ab in r_hit if ab not in cover]
        if not in_s7:
            guess, reason = "no AST", "isolate not in S7"
        elif not mapped:
            guess, reason = "not testable", "CARD links the gene to no antibiotic tested for this genus"
        elif unexplained:
            guess = "candidate"
            reason = (f"resistant to {','.join(unexplained)}, not covered by the PCR genes "
                      f"[{'; '.join(used) or 'none'}]")
        elif r_hit:
            guess = "consistent, explained"
            reason = f"resistant to {','.join(r_hit)}, also covered by the PCR genes [{'; '.join(used)}]"
        else:
            guess = "no phenotype"
            reason = f"susceptible (assumed) to {','.join(s_hit)}"
        if r_hit and s_hit and guess != "no phenotype":
            reason += f"; susceptible (assumed) to {','.join(s_hit)}"

        rows.append({
            "Sample_ID": sample, "Species": r.get("Species", ""), "Family": family,
            "Called_Genes": "; ".join(genes), "Variant_Status": r.get("Variant_Status", ""),
            "Family_Posterior": r.get("Family_Posterior"), "Coherent_Peptides": r.get("Coherent_Peptides"),
            "In_Panel_Family": in_panel_family, "Origin": origin, "Origin_Evidence": why,
            "Mechanism": "; ".join(mechs), "Drug_Classes": "; ".join(classes),
            "AST_Mapped": ",".join(mapped), "AST_Mapping": "; ".join(mapping[ab] for ab in mapped),
            "AST_Resistant": ",".join(r_hit), "AST_Unexplained_By_PCR": ",".join(unexplained),
            "AST_Guess": guess, "AST_Reasoning": reason,
        })
    calls = pd.DataFrame(rows, columns=CALL_COLUMNS)
    calls.to_csv(out / "new_calls.tsv", sep="\t", index=False)

    # isolate x antibiotic view
    by_drug = []
    for sample in run_samples:
        if sample not in resistant.index:
            continue                                  # no AST for this isolate
        gen = s7_genus.get(sample) or genus(species_of.get(sample, ""))
        res = resistant.get(sample, set())
        tested = tested_by_genus.get(gen, set())
        cover, used = pcr_explains(sample, tested)
        sub = calls[calls["Sample_ID"] == sample]
        for ab in sorted(tested):
            hits = sub[sub["AST_Mapped"].str.split(",").apply(lambda x: ab in x)] if len(sub) else sub
            acq = hits[hits["Origin"].isin(["likely acquired", "mixed"])]["Called_Genes"].tolist() if len(hits) else []
            chrom = hits[hits["Origin"].str.contains("chromosomal")]["Called_Genes"].tolist() if len(hits) else []
            if ab in res:
                verdict = ("explained by PCR genes" if ab in cover else
                           "explained only by new acquired call(s)" if acq else
                           "only chromosomal candidates" if chrom else "unexplained")
            else:
                verdict = "susceptible (assumed)" + ("; new call(s) without phenotype" if acq or chrom else "")
            by_drug.append({"Sample_ID": sample, "Genus": gen, "Antibiotic": ab,
                            "AST": "R" if ab in res else "S (assumed)",
                            "PCR_Genes_Covering": "; ".join(u for u in used if re.search(rf"[(,]{ab}[,)]", u)),
                            "New_Acquired_Calls": " | ".join(acq), "New_Chromosomal_Calls": " | ".join(chrom),
                            "Verdict": verdict})
    pd.DataFrame(by_drug, columns=["Sample_ID", "Genus", "Antibiotic", "AST", "PCR_Genes_Covering",
                                   "New_Acquired_Calls", "New_Chromosomal_Calls", "Verdict"]
                 ).to_csv(out / "new_calls_by_drug.tsv", sep="\t", index=False)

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


if "snakemake" in globals():                       # rule new_amr_calls (visualize_amr.smk)
    from types import SimpleNamespace
    sys.stderr = sys.stdout = open(snakemake.log[0], "w")
    main(SimpleNamespace(family_calls=snakemake.input.family_calls, aro_index=snakemake.input.aro_index,
                         aro_obo=snakemake.input.aro_obo, pathogens=snakemake.input.pathogens,
                         supplement=snakemake.input.supplement, out=os.path.dirname(snakemake.output.calls)),
         {str(k): [str(x) for x in v] for k, v in snakemake.params.families.items()})
elif __name__ == "__main__":
    args = parse_args()
    main(args, read_panel(args.config))
