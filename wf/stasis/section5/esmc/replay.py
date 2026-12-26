"""Recompute ESM-C activation contrasts from the archived sparse activations."""

from pathlib import Path
import hashlib, json, sys
import numpy as np
import pandas as pd

if not __debug__:
    raise RuntimeError("Run without -O")
root = Path(sys.argv[1])
for line in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
    digest, file = line.split()
    if hashlib.sha256((root / file).read_bytes()).hexdigest() != digest:
        raise ValueError(file)


def read(name):
    return pd.read_csv(root / (name + ".tsv"), sep="\t", keep_default_na=False)


seq = json.loads((root / "inputs.json").read_text())
assert len(seq) == 36 and all(
    hashlib.sha256(v.encode()).hexdigest() == k for k, v in seq.items()
)
encoded = read("encoded")
y = np.load(root / "sae.npz")["features"]
assert (
    y.shape == (len(encoded), 16384)
    and np.isfinite(y).all()
    and (y > 0).sum(axis=1).max() <= 64
)
for r in encoded.itertuples():
    assert seq[r.hash][r.offset - 1] == r.aa
encoded["row"] = np.arange(len(y))
calls = read("calls")
keys = ["protein", "gene", "pos", "kapk"]
anchors = calls[calls.tip == "bin_32"]
assert len(anchors) == 62 and (anchors.aa == anchors.kapk).all()
q = calls[calls.tip != "bin_32"]
assert len(q) == 936 and q.tip.nunique() == 19 and "bin_93" not in set(q.tip)
x = q[q.complete].merge(
    encoded, on=["hash", "aa", "offset"], validate="m:1", how="left"
)
assert len(x) == 875 and x.row.notna().all() and set(x.row) == set(encoded.row)
results = []
for key, group in x.groupby(keys):
    assert group.groupby("hash").offset.nunique().max() == 1
    match = group[group.aa == key[-1]]
    if match.empty:
        continue
    for alt in sorted(set(group.aa) - {key[-1]}):
        other = group[group.aa == alt]
        a = y[match.row.unique()]
        b = y[other.row.unique()]
        delta = b.mean(0) - a.mean(0)
        feature = int(abs(delta).argmax())
        pairs = b[:, None, :] - a[None, :, :]
        stable = (abs(pairs).argmax(2) == feature).all() and (
            pairs[:, :, feature] * delta[feature] > 0
        ).all()
        results.append(
            [
                *key,
                alt,
                len(a),
                len(b),
                feature,
                delta[feature],
                stable,
                min(len(a), len(b)) >= 2,
            ]
        )
z = pd.DataFrame(
    results,
    columns=keys
    + [
        "alt",
        "n_seq_match",
        "n_seq_alt",
        "feature",
        "delta",
        "stable",
        "multiple_both",
    ],
)
expected = read("contrasts")
j = z.merge(expected, on=keys + ["alt"], validate="1:1", suffixes=("", "_ref"))
assert len(j) == len(z) == len(expected) == 50 and len(z.drop_duplicates(keys)) == 49
for k in ["n_seq_match", "n_seq_alt", "feature", "stable", "multiple_both"]:
    assert (j[k] == j[k + "_ref"]).all()
np.testing.assert_allclose(j.delta, j.delta_ref, rtol=1e-6)
assert j[j.stable & j.multiple_both].protein.value_counts().to_dict() == {
    "MtrH": 6,
    "TyrRS": 2,
}
labels = read("atlas-labels").set_index("feature", verify_integrity=True)
assert (labels.status == 200).all()
for col in ["label", "category"]:
    assert (expected[col] == expected.feature.map(labels[col])).all()
rep = j[j.stable & j.multiple_both]
assert len(rep) == 8 and (rep.alt_tips == "TP1,TP2").sum() == 7
assert list(rep[rep.alt_tips != "TP1,TP2"].pos) == [112]
z.to_csv(sys.argv[2], sep="\t", index=False)
print(
    "50 contrasts at 49 of 62 positions, 8 consistent across multiple sequences per state, 7 restricted to the same two Tibetan alternative carriers"
)
