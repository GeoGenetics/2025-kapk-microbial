"""Summarise the 13480 feature on unedited matched modern proteins outside TyrRS."""

import pandas as pd, numpy as np, json
from pathlib import Path

if not __debug__:
    raise ValueError("Run without -O")
z = pd.read_csv("pairs.tsv", sep="\t")
seq = json.loads(Path("sequences.json").read_text())
raw = np.load("states.npz")
starts = dict(zip(raw["tags"], np.r_[0, np.cumsum(raw["lengths"])[:-1]]))
inds = raw["indices"]
values = raw["values"]
d = z[(z.subset == "matched") & (z.protein != "TyrRS")].drop_duplicates("background")
rows = []
for r in d.itertuples():
    s = seq[r.background]
    assert "X" not in s
    ix = starts[r.background] + np.arange(len(s))
    act = np.sum((inds[ix] == 13480) * values[ix], axis=1)
    for aa, val in zip(s, act):
        rows.append((r.protein, r.background, aa, val))
q = pd.DataFrame(rows, columns=["protein", "background", "aa", "activation"])
q["active"] = q.activation > 0
by = q.groupby(["protein", "aa"]).agg(
    n=("activation", "size"),
    detected=("active", "sum"),
    mean=("activation", "mean"),
    median=("activation", "median"),
)
by.to_csv("composition.tsv", sep="\t")
c = (
    q[q.aa.isin(["A", "S"])]
    .groupby("aa")
    .agg(
        n=("activation", "size"),
        detected=("active", "sum"),
        mean=("activation", "mean"),
        median=("activation", "median"),
    )
)
print(c.to_string())
g = by.reset_index().pivot(index="protein", columns="aa", values="mean")
print("mean A>S", sum(g.A > g.S), "families", len(g), "sequences", len(d))
print(
    "total",
    len(q),
    "non-A detected",
    q[q.aa != "A"].active.sum(),
    "of",
    len(q[q.aa != "A"]),
)
