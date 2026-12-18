"""Descriptive within-contig background, avoiding windows spanning contig boundaries."""

from pathlib import Path
import numpy as np, pandas as pd, sys

g = Path(sys.argv[1])
ac = g.parent / "across"


def rd(f):
    return pd.read_csv(f, sep="\t", keep_default_na=False)


b = rd(g / "members.tsv")
b = b[b.tip == "bin_32"].reset_index(drop=True)
tips = list(rd(g / "contributions.tsv").tip[:19])
q = np.load(ac / "arrays.npz")
p = q["protein"]
ref = q["aa"]
aa = q["called"]
a = aa[:, tips.index("A01")]
s = aa[:, tips.index("CH1")]
ind = q["valid"] & q["shared"] & (a > 0) & (s > 0)
m = rd("mtr.tsv")
db = []
for t in tips:
    v = m[t] != "-"
    db.append([t, v.sum(), sum(m.loc[v, t] != m.loc[v, "aa"])])
tbl = pd.DataFrame(db, columns=["tip", "Mtr_positions", "Mtr_differences"])
tbl.to_csv("per-genome.tsv", sep="\t", index=False)
print(tbl.to_string(index=False))
z = pd.DataFrame(
    dict(
        ct=b.contig.values[p[ind]],
        gene=b.name.values[p[ind]],
        first=q["first"][ind],
        vary=(ref[ind] != a[ind]) | (ref[ind] != s[ind]),
    )
)
counts = []
blocks = []
for ct, x in z.groupby("ct"):
    x = x.sort_values("first")
    if len(x) < 1421 or x.gene.isin(m.gene).any():
        continue
    score = np.r_[0, np.cumsum(x.vary)]
    n = score[1421:] - score[:-1421]
    counts.extend(n.tolist())
    for j in range(0, len(n), 1421):
        blocks.append((ct, int(x.iloc[j]["first"]), n[j]))
print(
    "block comparator",
    len(blocks),
    len(set(k[0] for k in blocks)),
    sum(k[2] == 0 for k in blocks),
    "median",
    np.median([k[2] for k in blocks]),
)
print("sliding comparator", len(counts), sum(v == 0 for v in counts), np.median(counts))
pd.DataFrame(blocks, columns=["contig", "genome_offset", "variable_positions"]).to_csv(
    "background-blocks.tsv", sep="\t", index=False
)
print("differences", z.vary.sum(), "of", len(z))
