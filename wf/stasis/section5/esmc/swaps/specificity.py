"""Look up only public feature identifiers. Estimate specificity outside the focal gene."""

import json, sys, requests, hashlib
import numpy as np, pandas as pd
from pathlib import Path

if not __debug__:
    raise ValueError("Run without -O")
p = Path(sys.argv[1])
p.mkdir(exist_ok=True)
t = pd.read_csv("comparisons.tsv", sep="\t", keep_default_na=False)
d = pd.read_csv("per-background.tsv", sep="\t", keep_default_na=False)
d = d[d.subset == "matched"].drop_duplicates("background")
s = json.loads(Path("sequences.json").read_text())
raw = np.load("states.npz")
starts = dict(zip(raw["tags"], np.r_[0, np.cumsum(raw["lengths"])[:-1]]))
inds = raw["indices"]
values = raw["values"]
meta = []
for i in sorted({int(x) for x in t.feature if str(x)}):
    path = p / str(i)
    if not path.exists():
        r = requests.get(
            "https://biohub.ai/esm/protein/api/v1alpha1/features/" + str(i), timeout=10
        )
        r.raise_for_status()
        assert r.json()["feature_index"] == i
        path.write_bytes(r.content)
    v = json.loads(path.read_bytes())
    assert v["feature_index"] == i
    meta.append(
        dict(
            feature=str(i),
            label=v["label"],
            category=v["category"],
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        )
    )
pd.DataFrame(meta).to_csv("features.tsv", sep="\t", index=False)
out = []
for r in t.itertuples():
    if not r.feature:
        continue
    a = []
    for u in d[d.protein != r.protein].itertuples():
        seq = s[u.background]
        ix = starts[u.background] + np.arange(len(seq))
        act = np.sum((inds[ix] == int(r.feature)) * values[ix], axis=1)
        a.extend(zip(seq, act))
    x = pd.DataFrame(a, columns=["aa", "val"])
    state = r.alt if float(r.median_delta) > 0 else r.ref
    hi = x[x.aa == state].val
    lo = x[x.aa != state].val
    other = x[x.aa == (r.ref if state == r.alt else r.alt)].val
    out.append(
        dict(
            protein=r.protein,
            pos=r.pos,
            ref=r.ref,
            alt=r.alt,
            feature=r.feature,
            high_aa=state,
            high_n=len(hi),
            high_active=int((hi > 0).sum()),
            other_n=len(other),
            other_active=int((other > 0).sum()),
            rest_n=len(lo),
            rest_active=int((lo > 0).sum()),
            high_frac=(hi > 0).mean(),
            rest_frac=(lo > 0).mean(),
            other_frac=(other > 0).mean(),
            different_protein_concordance=hi.mean() > other.mean(),
        )
    )
q = pd.DataFrame(out).merge(pd.DataFrame(meta), on="feature", validate="m:1")
t = t.merge(
    q, on=["protein", "pos", "ref", "alt", "feature"], how="left", validate="1:1"
)
t.to_csv("specificity.tsv", sep="\t", index=False)
m = t[t.two_contexts_both]
print(
    "replicated directional calls",
    len(m),
    "distinct IDs",
    m.feature.nunique(),
    "also higher in other proteins",
    sum(m.different_protein_concordance),
    "category",
    m.category.value_counts().to_dict(),
)
print(
    "median non-focal fraction",
    m.high_frac.median(),
    m.other_frac.median(),
    m.rest_frac.median(),
)
print(
    "discordant closest",
    t[t.both_directions & (t.unique_pairs >= 2) & ~t.consistent][
        ["protein", "pos", "ref", "alt"]
    ].values.tolist(),
)
print(
    "natural disagrees",
    t[t.all_match_natural.astype(str) == "False"][
        ["protein", "pos", "ref", "alt", "natural_feature", "feature", "label"]
    ].to_string(index=False),
)
print(
    "masked comparable",
    (m.masked_agrees.astype(str) == "True").sum(),
    len(m),
    "clean",
    (m[m.nearest_X > 5].masked_agrees.astype(str) == "True").sum(),
    len(m[m.nearest_X > 5]),
)
print(
    "strict contact",
    m[m.contact_difference != ""].contact_difference.astype(float).gt(0).sum(),
    len(m[m.contact_difference != ""]),
)
