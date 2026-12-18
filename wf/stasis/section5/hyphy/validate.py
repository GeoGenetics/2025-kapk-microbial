"""Audit genomic codons, amino acid calls and pruned unrooted tree splits."""

from pathlib import Path
import csv, hashlib, sys
from Bio import Phylo, SeqIO
from Bio.Seq import Seq
from collections import Counter

if not __debug__:
    raise ValueError("Run without -O")
g, h = map(Path, sys.argv[1:3])


def read(f):
    return list(csv.DictReader(f.open(), delimiter="\t"))


panel = {r["tree"]: r["tip"] for r in read(g.parent / "panel-A-tips.tsv")}
tree = Phylo.read(g.parent.parent / "one-tree/fixed/Uboth.treefile", "newick")
for t in tree.get_terminals():
    t.name = panel.get(t.name, t.name)
assert len(tree.get_terminals()) == 22 and "outgroup_GCA963719035" in [
    t.name for t in tree.get_terminals()
]


def splits(tree, keep):
    out = set()
    for clade in tree.get_nonterminals():
        a = {x.name for x in clade.get_terminals()} & keep
        b = keep - a
        if min(len(a), len(b)) >= 2:
            out.add(frozenset([frozenset(a), frozenset(b)]))
    return out


across = g.parent / "across"
cases = read(h / "aln/cases.tsv")
targets = {r["name"]: r for r in read(across / "joint-function/examples.tsv")}
idx = {
    r["gene"]: r
    for r in read(g / "members.tsv")
    if r["family"] in {s["family"] for s in targets.values()}
}
cds = {}
for group in sorted({r["group"] for r in idx.values()}):
    records = SeqIO.to_dict(SeqIO.parse(g / "inputs" / (group[1:] + ".fa"), "fasta"))
    for gid, r in idx.items():
        if r["group"] != group:
            continue
        s = records[r["contig"]].seq[int(r["start"]) - 1 : int(r["end"])]
        if r["strand"] == "-1":
            s = s.reverse_complement()
        cds[gid] = str(s)
proteins = {
    r.id: str(r.seq).rstrip("*")
    for r in SeqIO.parse(g / "focal.faa", "fasta")
    if r.id in idx
}
calls = read(across / "eco/calls.tsv")
for r in calls:
    i = r["id"]
    p = int(r["offset"]) - 1
    assert idx[i]["tip"] == r["tip"] and idx[i]["name"] == r["name"]
    assert hashlib.sha256(proteins[i].encode()).hexdigest() == r["hash"], i
    assert (
        proteins[i][p]
        == r["aa"]
        == str(Seq(cds[i][3 * p : 3 * p + 3]).translate(table=11))
    ), r
    if r["complete"] == "True":
        aa = str(Seq(cds[i]).translate(table=11, cds=True))
        assert aa == proteins[i], i
coords = read(h / "aln/coordinates.tsv")
counts = Counter()
for case in cases:
    gene = case["gene"]
    fam = targets[gene]["family"]
    t = Phylo.read(h / "aln" / (gene + ".nwk"), "newick")
    a = SeqIO.to_dict(SeqIO.parse(h / "aln" / (gene + ".fa"), "fasta"))
    assert set(a) == set(case["taxa"].split(",")) == {u.name for u in t.get_terminals()}
    assert splits(t, set(a)) == splits(tree, set(a)), gene
    pos = [int(r["position"]) - 1 for r in coords if r["gene"] == gene]
    for tip, rec in a.items():
        matches = [
            i
            for i, r in idx.items()
            if r["family"] == fam
            and r["tip"] == tip
            and (tip != "bin_32" or r["name"] == targets[gene]["gene"])
        ]
        assert len(matches) == 1, (gene, tip, matches)
        full = cds[matches[0]]
        codons = [full[k : k + 3] for k in range(0, len(full), 3)]
        assert len(rec.seq) == len(pos) * 3 and set(str(rec.seq)) <= set("ACGT")
        if tip == "bin_32":
            assert "".join(codons[j] for j in pos) == str(rec.seq)
        # Exact ordered, in-frame subsequence in the chosen genomic CDS.
        cursor = 0
        for n in range(0, len(rec.seq), 3):
            cursor = codons.index(str(rec.seq[n : n + 3]), cursor) + 1
        counts[gene] += len(pos)
print(
    "Protein calls",
    len(calls),
    "checked. Gene trees",
    len(cases),
    "checked. Total per-tip codons",
    sum(counts.values()),
)
