"""Freeze natural sequence features and sample covariates, with one row per genome and family."""

import sys, json, hashlib
import numpy as np, pandas as pd
from pathlib import Path
from Bio import Phylo

if not __debug__:
    raise ValueError("Run without -O")
g = Path(sys.argv[1])
a = g.parent / "across"


def rd(f):
    return pd.read_csv(f, sep="\t", keep_default_na=False)


e = Path("../../corrected")
q = rd(e / "calls.tsv")
meta = rd(a / "eco/metadata.tsv")
t = rd(g.parent / "panel-A-tips.tsv")
assert (
    len(meta) == 19 and meta.BioSample.nunique() == 19 and (meta.BioSample != "").all()
)
assert set(meta.tip) == set(q.tip) - {"bin_32"}
m = q[q.complete].drop_duplicates(["tip", "protein", "hash"]).copy()
assert not m.duplicated(["tip", "protein"]).any()
m = m[["tip", "protein", "hash", "n"]].merge(meta, on="tip", validate="m:1")
m["context0"] = m.context.str.split(",").str[0]
m["matched"] = m.n == m.protein.map(m[m.tip == "A01"].set_index("protein").n)
m["depth"] = m.title.str.extract(" (shallow|deep)-092012").fillna("")
m["plot"] = m.title.str.extract("(415-[1-3]) ").fillna("")
assert len(m["hash"].unique()) == 36
seq = json.loads((e / "inputs.json").read_text())
raw = np.load("../states.npz")
hidden = np.load("../../hidden.npz")
emb = dict(
    zip(hidden["tags"], np.split(hidden["59"], np.cumsum(hidden["lengths"])[:-1]))
)
starts = dict(zip(raw["tags"], np.r_[0, np.cumsum(raw["lengths"])[:-1]]))
inds = raw["indices"]
values = raw["values"]
rows = []
X = []
Y = []
Z = []
for tag, s in seq.items():
    assert hashlib.sha256(s.encode()).hexdigest() == tag
    i = starts[tag] + np.arange(len(s))
    sae = np.bincount(inds[i].ravel(), weights=values[i].ravel(), minlength=16384)
    rows.append(tag)
    X.append(sae / len(s))
    Y.append(emb[tag].mean(axis=0))
    Z.append((sae > 0).astype(float))
assert len(rows) == 36
m.to_csv("metadata.tsv", sep="\t", index=False)
for name, v in [("SAE", X), ("ESMC", Y), ("binary", Z)]:
    mat = np.array(v, dtype=float)
    mat /= np.linalg.norm(mat, axis=1, keepdims=True)
    np.savetxt(
        name + ".tsv", mat[:, np.any(mat != 0, axis=0)], delimiter="\t", fmt="%.13g"
    )
Path("hashes.txt").write_text("\n".join(rows) + "\n")
tr = Phylo.read(g.parent.parent / "one-tree/fixed/Uboth.treefile", "newick")
lookup = dict(zip(t.tip, t.tree))
assert len(tr.get_terminals()) == 22 and set(lookup[v] for v in meta.tip) <= {
    k.name for k in tr.get_terminals()
}
dist = np.array(
    [[tr.distance(lookup[x], lookup[y]) for y in meta.tip] for x in meta.tip]
)
assert (dist >= 0).all() and np.allclose(dist, dist.T)
pd.DataFrame(dist, index=meta.tip, columns=meta.tip).to_csv("patristic.tsv", sep="\t")
print(
    m[m.matched]
    .groupby("protein")
    .agg(
        tips=("tip", "size"),
        sequences=("hash", "nunique"),
        regions=("region", "nunique"),
    )
    .to_string()
)
print(
    "all matched:",
    m[m.matched].groupby("tip").size().loc[lambda s: s == 9].index.tolist(),
)
