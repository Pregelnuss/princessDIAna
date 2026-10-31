"""NCBI taxonomy (taxdump) helpers shared by the species identification scripts."""


class Taxonomy:
    def __init__(self, nodes_path, names_path, merged_path):
        self.parent = {}
        self.rank = {}
        with open(nodes_path) as f:
            for line in f:
                fields = line.split("\t|\t")
                self.parent[fields[0]] = fields[1]
                self.rank[fields[0]] = fields[2]

        self.name = {}
        with open(names_path) as f:
            for line in f:
                fields = line.split("\t|\t")
                if fields[3].startswith("scientific name"):
                    self.name[fields[0]] = fields[1]

        # Old TaxIDs that were merged into another one (UniProt headers can lag behind NCBI)
        self.merged = {}
        with open(merged_path) as f:
            for line in f:
                old, new = line.rstrip("\t|\n").split("\t|\t")
                self.merged[old] = new

    def resolve(self, taxid):
        taxid = str(taxid)
        return self.merged.get(taxid, taxid)

    def lineage(self, taxid):
        """TaxIDs from taxid up to the root, taxid included."""
        taxid = self.resolve(taxid)
        lineage = []
        while taxid in self.parent and taxid not in lineage:
            lineage.append(taxid)
            if self.parent[taxid] == taxid:  # root
                break
            taxid = self.parent[taxid]
        return lineage

    def at_rank(self, taxid, rank):
        """Ancestor of taxid at the given rank, None if taxid sits above that rank."""
        for t in self.lineage(taxid):
            if self.rank[t] == rank:
                return t
        return None

    def related(self, a, b):
        """True if one TaxID lies in the lineage of the other (e.g. species vs. strain or complex)."""
        a, b = self.resolve(a), self.resolve(b)
        return a in self.lineage(b) or b in self.lineage(a)
