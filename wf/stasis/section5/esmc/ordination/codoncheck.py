"""Codons on the common coordinates of A01, CH1 and bin_32."""

import pandas as pd, numpy as np, sys
from Bio.Seq import Seq
from pathlib import Path

if not __debug__:
    raise ValueError("Run without -O")
g = Path(sys.argv[1])
ac = g.parent / "across"


def rd(f):
    return pd.read_csv(f, sep="\t", keep_default_na=False)


b = rd(g / "members.tsv")
b = b[b.tip == "bin_32"].reset_index(drop=True)
tips = list(rd(g / "contributions.tsv").tip[:19])
q = np.load(ac / "arrays.npz")
p = q["protein"]
pos = q["pos"] + 1
ix = q["ix"]
ref = q["aa"]
gene = b.name.values[p]
d = rd("mtr.tsv")
look = {(gene[i], pos[i]): i for i in np.flatnonzero(np.isin(gene, d.gene.unique()))}
ind = np.array([look[v.gene, v.pos] for v in d.itertuples()])
assert "".join(map(chr, ref[ind])) == "".join(d.aa)
neg = b.strand.values[p] < 0
flip = np.arange(256, dtype="u1")
flip[list(b"ATGC")] = list(b"TACG")


def coding(data):
    c = data[ix[ind]].copy()
    j = neg[ind]
    c[j] = flip[c[j]]
    return [v.tobytes().decode() for v in c]


def translate(x):
    return "".join(str(Seq(i).translate(table=11)) for i in x)


d["bin_32"] = coding(q["base"])
out = []
for tip in ["bin_32", "A01", "CH1", "TP1", "TP2"]:
    if tip != "bin_32":
        cod = coding(np.fromfile(ac / (tip + ".seq"), dtype="u1"))
        d[tip + "_codon"] = [c if aa != "-" else "NNN" for c, aa in zip(cod, d[tip])]
    else:
        d["bin_32_codon"] = d.bin_32
    observed = d.aa if tip == "bin_32" else d[tip]
    ts = translate(d[tip + "_codon"])
    bad = [
        (v["sub"], v.pos, aa, nt)
        for (_, v), aa, nt in zip(d.iterrows(), observed, ts)
        if aa != "-" and nt != aa
    ]
    assert all(j == 1 and aa == "M" for g1, j, aa, nt in bad), bad
    print("start exceptions", tip, bad)
for l, r in [
    ("bin_32", "A01"),
    ("bin_32", "CH1"),
    ("A01", "CH1"),
    ("bin_32", "TP1"),
    ("bin_32", "TP2"),
]:
    v = d[(d[l + "_codon"] != "NNN") & (d[r + "_codon"] != "NNN")]
    for sub, t in [("Mtr", v), ("no_start", v[v.pos != 1]), *v.groupby("sub")]:
        a = t[l + "_codon"]
        b2 = t[r + "_codon"]
        lt = t.aa if l == "bin_32" else t[l]
        out.append(
            [
                l,
                r,
                sub,
                len(t),
                sum(i != j for i, j in zip("".join(a), "".join(b2))),
                sum(a != b2),
                sum(lt != t[r]),
                sum((a != b2) & (lt == t[r])),
            ]
        )
o = pd.DataFrame(
    out,
    columns="first second subunit positions nt_differences changed_codons changed_aa synonymous_codons".split(),
)
print(o[o.subunit.isin(["Mtr", "no_start"])].to_string(index=False))
o.to_csv("mtr-codons.tsv", sep="\t", index=False)
d.to_csv("mtr-columns.tsv", sep="\t", index=False)
# Compare nominally fixed eight-subunit block with callable windows, retaining contiguous stretches.
j = (
    q["valid"]
    & q["shared"]
    & (q["called"][:, tips.index("A01")] > 0)
    & (q["called"][:, tips.index("CH1")] > 0)
)
assert j[ind].all()
print("joint", j.sum())
for tip in ["A01", "CH1"]:
    a = q["called"][:, tips.index(tip)]
    print("vs", tip, (ref[j] != a[j]).sum())
