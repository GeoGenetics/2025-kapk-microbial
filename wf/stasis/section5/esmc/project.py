"""Reproject ESM-C hidden states through the Atlas-specific SAE and compare archived calls."""

import hashlib, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from safetensors.torch import load_file

if not __debug__:
    raise RuntimeError("Run without -O")
torch.set_num_threads(6)
root, hidden, atlas, source, labels, dest = map(Path, sys.argv[1:7])


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


assert (
    digest(atlas) == "ddc1417b42cffe2d7fc2ec31783a04ac88800e6a8f8c8542f1f92d8f4f16094c"
)


def read(name):
    return pd.read_csv(root / name, sep="\t", keep_default_na=False)


seq = json.loads((root / "inputs.json").read_text())
j = read("encoded.tsv")
h = np.load(hidden)
assert len(h["tags"]) == len(seq) == 36 and set(h["tags"]) == set(seq)
starts = {}
total = 0
for tag, n in zip(h["tags"], h["lengths"], strict=True):
    assert hashlib.sha256(seq[tag].encode()).hexdigest() == tag and len(seq[tag]) == n
    starts[tag] = total
    total += n
indices = []
for r in j.itertuples():
    assert 1 <= r.offset <= len(seq[r.hash]) and seq[r.hash][r.offset - 1] == r.aa
    indices.append(starts[r.hash] + r.offset - 1)
assert len(set(indices)) == len(indices) == 316


def states(k):
    z = h[str(k)]
    assert z.shape == (total, 2560)
    return torch.from_numpy(z[indices]).float()


# Load the pinned upstream module, whose forward method returns raw top-k values.
import importlib.util

assert (
    digest(source) == "b48e0b6ceea24dc6735364bfd60c87f7147f54da3634de595404891674740505"
)
spec = importlib.util.spec_from_file_location("reference_sae", source)
mod = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = mod
spec.loader.exec_module(mod)
m = mod.EsmcSaeLayer(mod.EsmcSaeParams(codebook_dim=16384, layer=60))
m.load_state_dict(load_file(str(atlas)), strict=True)
m.eval()
with torch.inference_mode():
    y = m(states(59)).feature_magnitudes.numpy()
assert np.isfinite(y).all() and (y > 0).sum(axis=1).max() <= 64
j["row"] = np.arange(len(j))
q = read("calls.tsv")
x = q[(q.tip != "bin_32") & q.complete].merge(
    j, on=["hash", "aa", "offset"], validate="m:1", how="left"
)
assert x.row.notna().all() and len(x) == 875
c = read("contrasts.tsv")
meta = pd.read_csv(labels, sep="\t", keep_default_na=False).set_index(
    "feature", verify_integrity=True
)
assert (meta.status == 200).all()
for r in c.itertuples():
    rows = x[
        (x.protein == r.protein)
        & (x.gene == r.gene)
        & (x.pos == r.pos)
        & (x.kapk == r.kapk)
    ]
    match = rows[rows.aa == r.kapk]
    alt = rows[rows.aa == r.alt]
    a = y[match.row.unique()]
    b = y[alt.row.unique()]
    assert (
        len(a) == r.n_seq_match
        and len(b) == r.n_seq_alt
        and set(alt.tip) == set(r.alt_tips.split(","))
    )
    delta = b.mean(0) - a.mean(0)
    u = int(abs(delta).argmax())
    diffs = b[:, None, :] - a[None, :, :]
    stable = (abs(diffs).argmax(2) == u).all() and (diffs[:, :, u] * delta[u] > 0).all()
    label = meta.loc[u, ["label", "category"]].to_list()
    c.loc[
        r.Index, ["feature", "delta", "stable", "multiple_both", "label", "category"]
    ] = [u, float(delta[u]), bool(stable), min(len(a), len(b)) >= 2, *label]

assert root.resolve() != dest.resolve()
dest.mkdir(exist_ok=True)
for name in ["calls.tsv", "encoded.tsv", "inputs.json"]:
    (dest / name).write_bytes((root / name).read_bytes())
(dest / "atlas-labels.tsv").write_bytes(labels.read_bytes())
np.savez_compressed(dest / "sae.npz", features=y)
c.to_csv(dest / "contrasts.tsv", sep="\t", index=False)
print(
    c[c.multiple_both][
        [
            "protein",
            "pos",
            "kapk",
            "alt",
            "alt_tips",
            "stable",
            "feature",
            "delta",
            "label",
        ]
    ].to_string(index=False)
)
