"""Recheck Mtr interchain contacts on independent structures using the dual-aligned subunits."""

import gzip, sys
import numpy as np, pandas as pd
from Bio.PDB import MMCIFParser
from scipy.spatial import cKDTree
from pathlib import Path

src = Path("interface.py").read_text()
exec(src[: src.index("p = m[m.pLDDT")])
z = rd("distinct-contacts.tsv")
records = []
for ref, letters in [("8Q54", "CDE"), ("9QTQ", "GJM")]:
    with gzip.open("pdb/" + ref + ".cif.gz", "rt") as f:
        structure = MMCIFParser(QUIET=True).get_structure("m", f)[0]
    for sub, c in zip("CDE", letters):
        q = z[(z.pdb == ref) & (z.chain == c)].drop_duplicates("pos")
        partners = [
            a
            for r in structure.get_residues()
            if r.parent.id != c and r.id[0] == " " and "CA" in r
            for a in r
            if a.element not in ("D", "H")
        ]
        t = cKDTree(np.stack([a.coord for a in partners]))
        for row in q.itertuples():
            res = structure[c][row.pdb_position]
            dist, j = t.query(
                np.stack([a.coord for a in res if a.element not in ("D", "H")])
            )
            records.append(
                (
                    ref,
                    sub,
                    row.pos,
                    row.pdb_position,
                    row.pdb_aa,
                    min(dist),
                    partners[j[np.argmin(dist)]].parent.parent.id,
                )
            )
x = pd.DataFrame(
    records,
    columns=[
        "reference",
        "sub",
        "pos",
        "target_pos",
        "target_aa",
        "distance",
        "partner_chain",
    ],
).merge(m, on=["sub", "pos"], validate="m:1")
x.to_csv("experimental.tsv", sep="\t", index=False)
for ref, d in x.groupby("reference"):
    for cut in (4, 5):
        test(d.assign(hit=d.distance <= cut), ref + "_" + str(cut))
        test(
            d.assign(hit=d.distance <= cut),
            ref + "_" + str(cut) + "_rotation",
            ["sub"],
            True,
        )
summary = pd.DataFrame(
    out,
    columns="analysis eligible variable contacts observed expected nominal_p".split(),
)
summary.to_csv("experimental-tests.tsv", sep="\t", index=False)
print(summary.round(4).to_string(index=False))
