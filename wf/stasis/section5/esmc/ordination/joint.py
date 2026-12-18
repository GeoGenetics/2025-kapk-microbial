"""Estimate non-additivity of raw SAE activations for natural, equal-length sequence pairs."""

import pandas as pd, numpy as np, json
from pathlib import Path
from scipy.sparse import csr_matrix

if not __debug__:
    raise ValueError("Run without -O")
from functools import lru_cache

s = json.loads(Path("../sequences.json").read_text())
s.update(json.loads(Path("sequences.json").read_text()))
states = {}
overlap = []
for file in ("../states.npz", "extra-states.npz"):
    a = np.load(file)
    idx = a["indices"]
    values = a["values"]
    for tag, start, n in zip(
        a["tags"], np.r_[0, np.cumsum(a["lengths"])[:-1]], a["lengths"], strict=True
    ):
        sl = slice(start, start + n)
        x = csr_matrix(
            (
                values[sl].astype(float).ravel(),
                idx[sl].ravel(),
                np.arange(0, 64 * n + 1, 64),
            ),
            shape=(n, 16384),
        )
        if tag in states:
            assert (states[tag] - x).nnz == 0
            overlap.append(tag)
        states[tag] = x
assert len(overlap) == 3


def norm(x):
    return np.sqrt(x.multiply(x).sum())


rows = []
t = pd.read_csv("combinations.tsv", sep="\t")
for r in t.itertuples():
    pos = np.array(list(map(int, r.positions.split(",")))) - 1
    x = states[r.left]
    y = states[r.right]
    assert (
        np.flatnonzero(np.array(list(s[r.left])) != np.array(list(s[r.right]))) == pos
    ).all()
    for a, b, side, keys in [
        (r.left, r.right, "forward", r.fwd),
        (r.right, r.left, "reverse", r.rev),
    ]:
        singles = keys.split(",")
        for i, key in zip(pos, singles, strict=True):
            assert s[key] == s[a][:i] + s[b][i] + s[a][i + 1 :]
        actual = states[b] - states[a]
        pred = sum(
            (states[key] - states[a] for key in singles), start=csr_matrix(actual.shape)
        )
        for which, subset in [
            ("all", np.arange(len(s[a]))),
            ("changed", pos),
            ("unchanged", np.setdiff1d(np.arange(len(s[a])), pos)),
        ]:
            v = actual[subset]
            w = pred[subset]
            length = norm(v)
            assert length > 0 and norm(w) > 0
            rows.append(
                dict(
                    pair=r.Index,
                    protein=r.protein,
                    n=r.n,
                    n_focal=r.n_focal,
                    direction=side,
                    scope=which,
                    actual_l2=length,
                    predicted_l2=norm(w),
                    cosine=v.multiply(w).sum() / (length * norm(w)),
                    relative_residual=norm(v - w) / length,
                )
            )
z = pd.DataFrame(rows)
assert (
    len(z) == 198 and np.isfinite(z.cosine).all() and (abs(z.cosine) <= 1 + 1e-10).all()
)
z.to_csv("nonadditivity.tsv", sep="\t", index=False)
u = (
    z.groupby(["pair", "protein", "n", "n_focal", "scope"])[
        ["relative_residual", "cosine"]
    ]
    .mean()
    .reset_index()
)
print("Both directions averaged per pair")
print(u.groupby("scope")[["relative_residual", "cosine"]].median())
a = u[u.scope == "all"]
print(
    a.groupby("protein").agg(
        pairs=("n", "size"),
        median_cosine=("cosine", "median"),
        median_residual=("relative_residual", "median"),
    )
)
print(
    "all focal",
    len(a[a.n == a.n_focal]),
    "all pairs cosine quartiles",
    a.cosine.quantile([0.25, 0.5, 0.75]).tolist(),
)
print(
    "double changes",
    len(a[a.n == 2]),
    "median residual",
    a[a.n == 2].relative_residual.median(),
)
assert np.allclose(
    z[(z.n == 2) & (z.direction == "forward")].relative_residual,
    z[(z.n == 2) & (z.direction == "reverse")].relative_residual,
)
q = pd.read_csv("../../corrected/calls.tsv", sep="\t")
m = pd.read_csv("metadata.tsv", sep="\t")
x = m[(m.protein == "TyrRS") & m.matched].merge(
    q[(q.protein == "TyrRS") & (q.pos == 112)][["tip", "aa"]], on="tip"
)
print(x[["tip", "depth", "plot", "context0", "aa"]].to_string(index=False))
x.to_csv("TyrRS112.tsv", sep="\t", index=False)
print("direct plot pairs")
for p, r in x.dropna(subset=["plot"]).groupby("plot"):
    print(p, dict(zip(r.depth, r.aa)))
