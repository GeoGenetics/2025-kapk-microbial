"""Recalculate interfaces from all five A01 models. Assess exposure on separated chains."""

import pandas as pd, numpy as np, sys, json, hashlib
from pathlib import Path
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor

if not __debug__:
    raise ValueError("Run without -O")
g = Path(sys.argv[1])
ac = g.parent / "across"
src = g.parent.parent / "protein22/mtr8/complex-25219674"
m = pd.read_csv(ac / "A01-Mtr8.tsv", sep="\t")
focal = pd.read_csv(ac / "focal-retention.tsv", sep="\t", keep_default_na=False)
model_files = sorted(src.glob("*unrelaxed_rank_00*.pdb"))
assert len(model_files) == 5


def model(f):
    rank = int(f.name.split("rank_")[1][:3])
    p = PDBParser(QUIET=True).get_structure("m", f)[0]
    rs = [r for c in p for r in c]
    ca = np.stack([r["CA"].coord for r in rs])
    chains = np.array([r.parent.id for r in rs])
    assert "".join(seq1(r.resname) for r in rs) == "".join(m.AA)
    assert np.array_equal(chains, m.chain)
    atoms = [
        (i, a.coord) for i, r in enumerate(rs) for a in r if a.element not in ("H", "D")
    ]
    idx = np.array([i for i, _ in atoms])
    xyz = np.stack([x for _, x in atoms])
    rows = []
    for c in p:
        ids = np.flatnonzero(chains == c.id)
        other = np.flatnonzero(chains != c.id)
        dist, j = cKDTree(ca[other]).query(ca[ids])
        if rank == 1:
            ShrakeRupley(n_points=160).compute(c, level="R")
            assert abs(m.nearest_CA.values[ids] - dist).max() < 0.011
        outside = chains[idx] != c.id
        da, _ = cKDTree(xyz[outside]).query(xyz[~outside])
        byres = np.full(len(rs), np.inf)
        np.minimum.at(byres, idx[~outside], da)
        for i, cd in zip(ids, dist):
            rows.append(
                [
                    rank,
                    i,
                    rs[i]["CA"].bfactor,
                    cd,
                    byres[i],
                    getattr(rs[i], "sasa", None),
                ]
            )
    return pd.DataFrame(
        rows, columns=["rank", "i", "confidence", "CA", "heavy", "area"]
    )


with ProcessPoolExecutor(5) as pool:
    res = pd.concat(pool.map(model, model_files))
res.to_csv("geometry.tsv", sep="\t", index=False)
q = m.copy()
q["i"] = q.index
q = q[q.eligible].merge(focal[focal["sub"] != ""], on=["sub", "pos"], validate="1:1")
q["area"] = res[res["rank"] == 1].set_index("i").area.reindex(q.i).values
assert len(q) == 1421 and q.area.notna().all()
print("assembled geometry records", len(res), "callable", len(q), flush=True)
q.to_csv("mtr.tsv", sep="\t", index=False)
