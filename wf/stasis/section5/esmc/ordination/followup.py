"""Orthogonal evidence for TyrRS and conditional contact overlap in the selected loci."""

import os, sys, collections, hashlib, gzip
from pathlib import Path
import numpy as np, pandas as pd, pysam
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.PDB import MMCIFParser
from scipy.stats import hypergeom, false_discovery_control

if not __debug__:
    raise ValueError("Run without -O")
g = Path(sys.argv[1])
ac = g.parent / "across"
h = Path(sys.argv[2])


def rd(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


b = rd(g / "members.tsv")
gene = b[b.gene == "GO_1440"].iloc[0]
ct = gene.contig
assert ct == "k141_72789" and gene.strand == 1 and gene.start == 18225
seq = next(r for r in SeqIO.parse(g / "inputs/O.fa", "fasta") if r.id == ct).seq
aln = rd(h / "aln/coordinates.tsv")
aln = aln[aln.gene == "TyrRS"].set_index("position")
cand = rd(ac / "plotted-TyrRS.tsv")
f = pysam.AlignmentFile(Path((ac / "damage-input.txt").read_text().splitlines()[0]))
cl = f.header.get("PG")[0]["CL"]
assert "119_50/" in cl and "-k 1000 " in cl and f.get_reference_length(ct) == len(seq)
# Source scaffold aligned to the polished gene. Check the original BAM reference via MD.
bref = {}
for line in open(g.parent.parent / "function22/decision22/O.blast"):
    geneid, ch, i, j, x, y, pct, n, bits, qo, so = line.split()
    if geneid != "O_k141_72789_25":
        continue
    bref[ch] = dict(enumerate(so.replace("-", ""), int(x)))
assert len(bref) == 2 and len(bref[ct]) == 1032
rows = []
codons = []
for v in cand.itertuples():
    pos = v.pos
    bp = gene.start + 3 * (pos - 1)
    trip = str(seq[bp - 1 : bp + 2])
    assert str(Seq(trip).translate()) == v.aa
    if pos in aln.index:
        idx = 3 * (aln.loc[pos, "codon"] - 1)
        for r in SeqIO.parse(h / "aln/TyrRS.fa", "fasta"):
            if r.id == "bin_32":
                assert str(r.seq[idx : idx + 3]) == trip
            codons.append([pos, r.id, str(r.seq[idx : idx + 3])])
    calls = []
    for x in f.fetch(ct, bp - 1, bp + 2):
        if x.is_unmapped or x.is_supplementary or not x.query_name.startswith("M_"):
            continue
        t = {}
        for qi, ri, nt in x.get_aligned_pairs(matches_only=True, with_seq=True):
            if bp <= ri + 1 <= bp + 2:
                assert nt.upper() == bref[ct][ri + 1]
                if (
                    x.query_qualities[qi] >= 20
                    and min(qi, x.query_length - 1 - qi) >= 5
                ):
                    t[ri + 1] = qi
        if len(t) != 3 or t[bp + 2] - t[bp] != 2:
            continue
        calls.append((x, x.query_sequence[t[bp] : t[bp] + 3]))
    assert len({x.query_name for x, c in calls}) == len(calls)

    def dedup(l):
        return list(
            {
                (x.reference_start, x.reference_end): (x, c)
                for x, c in sorted(
                    l, key=lambda z: (sum(z[0].query_qualities), z[0].query_name)
                )
            }.values()
        )

    for label, data in [
        ("all", calls),
        ("spans", dedup(calls)),
        (
            "primary_no_XS_spans",
            dedup(
                [(x, c) for x, c in calls if not x.is_secondary and not x.has_tag("XS")]
            ),
        ),
    ]:
        counts = collections.Counter(c for x, c in data)
        rows.append(
            [
                pos,
                bp,
                label,
                trip,
                v.aa,
                len(data),
                counts[trip],
                sum(str(Seq(c).translate()) == v.aa for x, c in data),
                sum(x.is_reverse for x, c in data if c == trip),
                str(dict(counts)),
            ]
        )
df = pd.DataFrame(
    rows,
    columns=[
        "pos",
        "bp",
        "set",
        "codon",
        "aa",
        "n",
        "codon_support",
        "aa_support",
        "reverse_support",
        "counts",
    ],
)
df.to_csv("TyrRS-read-check.tsv", sep="\t", index=False)
pd.DataFrame(codons, columns=["position", "tip", "codon"]).to_csv(
    "codons.tsv", sep="\t", index=False
)
print(df[df.pos.isin([112, 210])].to_string(index=False))
with gzip.open("pdb/1J1U-assembly1.cif.gz", "rt") as f:
    structure = MMCIFParser(QUIET=True).get_structure("m", f)[0]
assert structure["A"][182].resname == "GLU"
d = structure["A"][182]["OE2"] - structure["B-2"][569]["OP2"]
assert abs(d - 2.52472) < 0.001
q = rd("distinct-contacts.tsv")
m = rd(ac / "A01-Mtr8.tsv")
m = m[m.eligible].copy()
m["protein"] = "Mtr" + m["sub"]
m = m.merge(
    rd(ac / "focal-retention.tsv").query("sub != ''")[
        ["sub", "pos", "called", "different"]
    ],
    on=["sub", "pos"],
    validate="1:1",
)
assert (
    len(m) == 1421 and m.variable.sum() == 37 and all(m.variable == (m.different > 0))
)
m["interface"] = (m.nearest_CA <= 8) & (m.PAE_nearest_chain <= 10) & (m.pLDDT >= 70)
m[m.interface].to_csv("predicted-interface.tsv", sep="\t", index=False)
out = []


def test(df, case, threshold):
    assert not df.duplicated(["protein", "pos"]).any()
    obs = int((df.variable & df.hit).sum())
    prob = np.array([1.0])
    for _, d in df.groupby(["protein", "called"]):
        N = len(d)
        n = int(d.hit.sum())
        K = int(d.variable.sum())
        prob = np.convolve(prob, hypergeom.pmf(np.arange(min(n, K) + 1), N, K, n))
    assert abs(prob.sum() - 1) < 1e-8
    out.append(
        [
            case,
            threshold,
            len(df),
            int(df.variable.sum()),
            int(df.hit.sum()),
            obs,
            round(np.dot(np.arange(len(prob)), prob), 4),
            min(1.0, 2 * min(prob[: obs + 1].sum(), prob[obs:].sum())),
        ]
    )


for cut in [5, 8]:
    for (ref, ligand), v in q.groupby(["pdb", "ligand"]):
        test(v.assign(hit=v.angstrom <= cut), ref + " " + ligand, cut)
test(m[m.pLDDT >= 70].assign(hit=m.interface), "Mtr predicted interchain CA", 8)
out = pd.DataFrame(
    out,
    columns=[
        "map",
        "cutoff_A",
        "eligible",
        "variable",
        "contact",
        "variable_contact",
        "expected",
        "p",
    ],
)
out["q"] = false_discovery_control(out.p)
out.to_csv("overlap.tsv", index=False, sep="\t")
print(
    out[(out.cutoff_A == 5) | (out["map"].str.startswith("Mtr"))]
    .round(4)
    .to_string(index=False)
)
print("min q", out.q.min())
