"""Sensitivity of the interchain overlap to model, structural definition and sampling."""

import numpy as np, pandas as pd
from scipy.stats import hypergeom

if not __debug__:
    raise ValueError("Run without -O")


def rd(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


g = rd("geometry.tsv")
m = rd("mtr.tsv")
meta = rd("metadata.tsv").drop_duplicates("tip")
m["area_bin"] = m.groupby("sub").area.transform(
    lambda s: pd.qcut(s.rank(method="first"), 4, labels=False)
)
m["sector"] = (m.pos - 1) // 30
m["nearest_partner"] = m.nearest_chain.map(m.set_index("chain")["sub"].to_dict())
assert (m.nearest_partner != m["sub"]).all()
out = []


def test(df, label, cols=["sub", "called"], rotate=False):
    p = np.array([1.0])
    obs = int((df.hit & df.variable).sum())
    for _, d in df.groupby(cols):
        n = len(d)
        k = int(d.hit.sum())
        v = int(d.variable.sum())
        if not v or not k:
            continue
        if rotate:
            d = d.sort_values("pos")
            w = d.variable.values.astype(int)
            x = d.hit.values.astype(int)
            a = np.bincount([int(np.roll(w, i) @ x) for i in range(len(x))]) / len(x)
        else:
            a = hypergeom.pmf(np.arange(min(k, v) + 1), n, k, v)
        p = np.convolve(p, a)
    assert abs(p.sum() - 1) < 1e-8
    out.append(
        [
            label,
            len(df),
            int(df.variable.sum()),
            int(df.hit.sum()),
            obs,
            float(np.dot(np.arange(len(p)), p)),
            min(1.0, 2 * min(p[: obs + 1].sum(), p[obs:].sum())),
        ]
    )


p = m[m.pLDDT >= 70].copy()
p["hit"] = (p.nearest_CA <= 8) & (p.PAE_nearest_chain <= 10)
test(p, "main")
test(p, "exposure", ["sub", "called", "area_bin"])
test(p, "local30", ["sub", "called", "sector"])
test(p, "secondary", ["sub", "called", "sse"])
test(p, "rotate", ["sub"], True)
test(p, "rotate_coverage", ["sub", "called"], True)
test(p[p["sub"] != "H"], "omit_H")
test(p[p["sub"] != "C"], "omit_C")
for case, tips in [
    ("non_Tibet", meta.loc[meta.region != "Tibetan Plateau", "tip"]),
    ("source", meta.loc[meta.context0 == "Source sample", "tip"]),
]:
    x = p.copy()
    v = x[list(tips)]
    x["called"] = (v != "-").sum(axis=1)
    x["variable"] = ((v != "-") & v.ne(x.aa, axis=0)).any(axis=1)
    test(x[x.called > 0], case)
for method, cut in [
    ("CA", 7),
    ("CA", 8),
    ("CA", 9),
    ("CA", 10),
    ("heavy", 4),
    ("heavy", 5),
]:
    w = g.pivot(index="i", columns="rank", values=method)
    q = g.pivot(index="i", columns="rank", values="confidence")
    for r in range(1, 6):
        x = m[m.i.map(q[r]) >= 70].copy()
        x["hit"] = x.i.map(w[r]) <= cut
        test(x, f"{method}_{cut}_model{r}")
    x = m[m.i.map((q >= 70).sum(axis=1)) >= 3].copy()
    x["hit"] = x.i.map(((w <= cut) & (q >= 70)).sum(axis=1)) >= 3
    test(x, f"{method}_{cut}_majority")
    test(x, f"{method}_{cut}_majority_exposed", ["sub", "called", "area_bin"])
summ = pd.DataFrame(
    out,
    columns="analysis eligible variable contacts observed expected nominal_p".split(),
)
summ.to_csv("interface-tests.tsv", sep="\t", index=False)
print(summ.iloc[:10].round(5).to_string(index=False))
print(summ[summ.analysis.str.endswith("_majority")].round(5).to_string(index=False))
print(
    p[p.hit & p.variable][
        ["sub", "pos", "aa", "nearest_partner", "nearest_CA"]
    ].to_string(index=False)
)
p.groupby(["sub", "nearest_partner"]).agg(
    positions=("pos", "size"), interfacial=("hit", "sum")
).to_csv("partners.tsv", sep="\t")
