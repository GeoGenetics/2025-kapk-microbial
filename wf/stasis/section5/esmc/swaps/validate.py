"""Cross-check paired design, inherited states and effect directions."""

import numpy as np, pandas as pd, sys, json, hashlib
from pathlib import Path

if not __debug__:
    raise ValueError("Run without -O")


def table(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


e = Path(sys.argv[1])
s = json.loads(Path("sequences.json").read_text())
assert len(s) == 390 and all(
    hashlib.sha256(v.encode()).hexdigest() == k for k, v in s.items()
)
wt = json.loads((e / "inputs.json").read_text())
j = table(e / "calls.tsv")
d = table("per-background.tsv")
t = table("comparisons.tsv")
state = np.load("states.npz")
assert (
    len(d) == 383
    and len(t) == 64
    and len(t[["protein", "pos"]].drop_duplicates()) == 62
)
actual = set(map(tuple, t[["protein", "pos", "ref", "alt"]].values))
expected = set(map(tuple, j[j.aa != j.kapk][["protein", "pos", "kapk", "aa"]].values))
assert actual == expected
assert len(d[d.subset == "KapK_X"]) == 64
starts = dict(zip(state["tags"], np.r_[0, np.cumsum(state["lengths"])[:-1]]))
inds = state["indices"]
values = state["values"]
native = np.load(sys.argv[2])
source = dict(
    zip(native["tags"], np.split(native["59"], np.cumsum(native["lengths"])[:-1]))
)
matrix = state["focal"]


def act(tag, i):
    n = starts[tag] + i
    return dict(zip(inds[n].tolist(), values[n].tolist()))


for row in d.itertuples():
    i = row.offset - 1
    a = s[row.a]
    b = s[row.b]
    assert [k for k, (x, y) in enumerate(zip(a, b, strict=True)) if x != y] == [i]
    assert (a[i], b[i]) == (row.ref, row.alt)
    assert row.background == (row.a if row.direction == "forward" else row.b)
    if row.background in wt:
        np.testing.assert_array_equal(
            matrix[row.Index, int(row.direction == "reverse")],
            source[row.background][i],
        )
    l = act(row.a, i)
    r = act(row.b, i)
    diff = {k: r.get(k, 0) - l.get(k, 0) for k in set(l) | set(r)}
    assert (
        row.feature == max(diff, key=lambda k: abs(diff[k]))
        and abs(row.delta - diff[row.feature]) < 1e-5
    )
m = d[d.subset == "matched"]
for row in t.itertuples():
    x = m[(m.protein == row.protein) & (m.pos == row.pos) & (m.alt == row.alt)]
    assert row.unique_pairs == len(
        {s[r.a][: r.offset - 1] + s[r.a][r.offset :] for r in x.itertuples()}
    )
    assert row.both_directions == (len(set(x.native)) == 2)
    assert row.two_contexts_both == (
        row.both_directions
        and row.unique_pairs >= 2
        and len(set(zip(x.feature, np.sign(x.delta)))) == 1
    )
print(
    "All 64 observed contrasts, 383 pairs, native contexts, directions and dominant changes validated."
)
