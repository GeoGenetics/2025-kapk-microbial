"""Estimate model effects of one change in naturally observed sequence contexts."""

from pathlib import Path
import pandas as pd, numpy as np, sys, json, hashlib

if not __debug__:
    raise ValueError("Run without -O")
eco = Path(sys.argv[1])


def read(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


z = read("pairs.tsv")
models = read("structure.tsv").set_index(["protein", "pos"])
seq = json.loads(Path("sequences.json").read_text())
k = ["protein", "pos", "ref", "alt"]
a = np.load("states.npz")
assert set(a["tags"]) == set(seq)
starts = dict(zip(a["tags"], np.r_[0, np.cumsum(a["lengths"])[:-1]]))
ids = a["indices"]
values = a["values"]
focal = a["focal"]
distance = a["distance"]
assert len(focal) == len(z) and np.isfinite(distance).all() and np.isfinite(focal).all()


def features(tag, pos):
    i = starts[tag] + pos - 1
    x = np.zeros(16384, dtype=np.float32)
    x[ids[i]] = values[i]
    return x


# The new hook on the input of block 60 must reproduce the archived output of block 59.
j = read(eco / "encoded.tsv")
old = np.load(eco / "sae.npz")["features"]
y = np.stack([features(r.hash, r.offset) for r in j.itertuples()])
assert (y.argmax(1) == old.argmax(1)).all()
print(
    "prior top-1 concordance",
    len(y),
    "active-set differences",
    sum(np.any((y > 0) != (old > 0), 1)),
    "max deviation",
    abs(y - old).max(),
)
assert np.array_equal(y > 0, old > 0)
baseline = read(eco / "contrasts.tsv").rename(columns={"kapk": "ref"}).set_index(k)
dist = np.split(distance, np.cumsum(z.length.values)[:-1])
measures = []
for t in z.itertuples():
    pos = t.offset
    i = pos - 1
    da = features(t.a, pos)
    db = features(t.b, pos)
    delta = db - da
    assert seq[t.a][i] == t.ref and seq[t.b][i] == t.alt
    assert seq[t.a][:i] + seq[t.a][i + 1 :] == seq[t.b][:i] + seq[t.b][i + 1 :]
    assert seq[t.background][i] == t.native and t.background in (t.a, t.b)
    u = int(np.argmax(abs(delta)))
    v = float(delta[u])
    assert v != 0
    d = dist[t.Index]
    assert np.isclose(
        d[i], np.linalg.norm(focal[t.Index, 1] - focal[t.Index, 0]), rtol=1e-5
    )
    info = dict(
        feature=u,
        delta=v,
        sae_l2=np.linalg.norm(delta),
        hidden_l2=d[i],
        max_at_site=bool(np.argmax(d) == i),
        energy_at_site=d[i] ** 2 / (d**2).sum(),
    )
    if t.subset == "matched":
        r = models.loc[t.protein, t.pos]
        if r.pairs:
            near = np.array(list(map(int, r.near.split(",")))) - 1
            far = np.array(list(map(int, r.control.split(",")))) - 1
            info.update(
                near_mean=np.mean(d[near]),
                control_mean=np.mean(d[far]),
                contact_difference=np.mean(d[near] - d[far]),
            )
    measures.append(info)
z = pd.concat([z, pd.DataFrame(measures)], axis=1)
z.to_csv("per-background.tsv", sep="\t", index=False)
rows = []
for key, allrows in z.groupby(k):
    x = allrows[allrows.subset == "matched"]
    assert len(x) > 0
    # If reverse and forward yield the same pair there is only one non-focal context.
    u = x.drop_duplicates(["a", "b"])
    v = allrows[allrows.subset == "KapK_X"].iloc[0]
    fwd = sum(x.direction == "forward")
    rev = sum(x.direction == "reverse")
    same = u.feature.nunique() == 1 and np.sign(u.delta).nunique() == 1
    item = dict(zip(k, key))
    item.update(
        alt_carriers=v.alt_tips,
        forward=fwd,
        reverse=rev,
        unique_pairs=len(u),
        both_directions=min(fwd, rev) > 0,
        two_per_state=min(fwd, rev) >= 2,
        consistent=bool(same),
        two_contexts_both=bool(min(fwd, rev) > 0 and len(u) >= 2 and same),
        feature=int(u.feature.iloc[0]) if same else "",
        median_delta=u.delta.median() if same else "",
        max_at_site_all=u.max_at_site.all(),
        median_site_energy=u.energy_at_site.median(),
        masked_feature=v.feature,
        nearest_X=v.near_X,
        masked_agrees=(
            (v.feature == u.feature.iloc[0] and v.delta * u.delta.iloc[0] > 0)
            if same
            else ""
        ),
        contact_difference=(
            u.contact_difference.median() if u.contact_difference.notna().any() else ""
        ),
    )
    if key in baseline.index:
        prior = baseline.loc[key]
        agree = (u.feature == prior.feature) & (u.delta * prior.delta > 0)
        item.update(
            natural_feature=prior.feature,
            natural_label=prior.label,
            natural_repeated=bool(prior.stable and prior.multiple_both),
            all_match_natural=bool(agree.all()),
        )
    rows.append(item)
out = (
    pd.DataFrame(rows)
    .fillna("")
    .merge(models.reset_index(), on=["protein", "pos"], validate="m:1")
)
out.to_csv("comparisons.tsv", sep="\t", index=False)
assert len(out) == 64
print(
    "all sites",
    len(out),
    "both directions",
    out.both_directions.sum(),
    "two contexts",
    sum(out.both_directions & (out.unique_pairs >= 2)),
    "consistent with both & 2 contexts",
    sum(out.two_contexts_both),
    "two sequences per state",
    out.two_per_state.sum(),
)
print(
    "prior match",
    sum(out.all_match_natural == True),
    "of",
    sum(out.natural_feature != ""),
    "both & 2",
    sum((out.all_match_natural == True) & out.two_contexts_both),
)
print(
    "masked agreement",
    sum(out.masked_agrees == True),
    "of",
    sum(out.consistent),
    "masked agreement without nearby X",
    sum((out.masked_agrees == True) & (out.nearest_X > 5)),
    "of",
    sum(out.consistent & (out.nearest_X > 5)),
)
print(
    "focal peak",
    sum(out.max_at_site_all),
    "site energy median",
    out.median_site_energy.median(),
)
valid = (
    out.loc[out.contact_difference != ""]
    .groupby(["protein", "pos"])
    .contact_difference.median()
)
print("contact higher", sum(valid > 0), "of", len(valid))
print(
    out.loc[
        out.natural_repeated == True,
        [
            "protein",
            "pos",
            "ref",
            "alt",
            "forward",
            "reverse",
            "unique_pairs",
            "feature",
            "median_delta",
            "masked_feature",
            "nearest_X",
            "contact_difference",
        ],
    ].to_string(index=False)
)
