"""Verify site annotations and reconstruct the spatial comparison set."""

from pathlib import Path
import pandas as pd, numpy as np, sys, json, hashlib
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

if not __debug__:
    raise ValueError("Run without -O")
g = Path(sys.argv[1])
across = g.parent / "across"
multi = g.parent.parent / "protein22/mtr8/complex-25219674"


def read(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


calls = read(sys.argv[2] + "/calls.tsv")
s = json.loads(Path(sys.argv[2] + "/inputs.json").read_text())
d = read("pairs.tsv")
models = {}
records = []
for name, rows in d.groupby("protein"):
    if name.startswith("Mtr"):
        a = read(across / "A01-Mtr8.tsv")
        z = a[a["sub"] == name[-1]]
        (f,) = [*multi.glob("*unrelaxed_rank_001*.pdb")]
        template = "A01"
    else:
        z = read(across / ("plotted-" + name + ".tsv"))
        f = across / z.file.iloc[0]
        template = z.template.iloc[0]
        assert set(z.sha256) == {hashlib.sha256(f.read_bytes()).hexdigest()}
    (c,) = z.chain.unique()
    if f not in models:
        models[f] = PDBParser(QUIET=True).get_structure("m", str(f))[0]
    chain = models[f][c]
    coords = np.stack([r["CA"].coord for r in chain])
    conf = np.array([r["CA"].bfactor for r in chain])
    seq = "".join(seq1(r.resname) for r in chain)
    assert [r.id[1] for r in chain] == list(range(1, len(seq) + 1))
    (tag,) = calls[(calls.protein == name) & (calls.tip == template)]["hash"].unique()
    assert seq == s[tag], (name, template, len(seq), len(s[tag]))
    for p in sorted(rows.pos.unique()):
        i = p - 1
        t = z[z.pos == p].iloc[0]
        assert (
            np.linalg.norm(coords[i] - np.array([t.Cartn_x, t.Cartn_y, t.Cartn_z]))
            < 0.005
        )
        assert abs(t.pLDDT - conf[i]) < 0.02
        dist = np.linalg.norm(coords - coords[i], axis=1)
        near = []
        far = []
        for j in np.flatnonzero(dist <= 8):
            k = 2 * i - j
            if (
                abs(j - i) >= 6
                and 0 <= k < len(seq)
                and dist[k] >= 12
                and min(conf[i], conf[j], conf[k]) >= 70
            ):
                near.append(int(j + 1))
                far.append(int(k + 1))
        records.append(
            dict(
                protein=name,
                pos=p,
                template=template,
                template_aa=seq[i],
                pLDDT=conf[i],
                sse=t.sse,
                chain=c,
                nearest_other_CA=t.get("nearest_CA", ""),
                near=",".join(map(str, near)),
                control=",".join(map(str, far)),
                pairs=len(near),
                model_hash=hashlib.sha256(f.read_bytes()).hexdigest(),
            )
        )
out = pd.DataFrame(records)
assert len(out) == 62
print(
    "structure sites",
    len(out),
    "with matched contacts",
    sum(out.pairs > 0),
    "CA pairs",
    out.pairs.sum(),
)
out.to_csv("structure.tsv", sep="\t", index=False)
