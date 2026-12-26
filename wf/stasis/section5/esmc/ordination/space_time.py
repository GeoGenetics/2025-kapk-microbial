"""Use identical columns for all three distances in each KapK, modern A, modern B comparison."""

import sys, itertools
from pathlib import Path
import numpy as np, pandas as pd
from Bio import SeqIO

if not __debug__:
    raise ValueError("Run without -O")
g = Path(sys.argv[1])
ac = g.parent / "across"


def rd(f):
    return pd.read_csv(f, sep="\t", keep_default_na=False)


meta = rd(ac / "eco/metadata.tsv").set_index("tip")
a = np.load(ac / "arrays.npz")
tips = list(rd(g / "contributions.tsv").tip[:19])
assert len(set(tips)) == 19 and set(tips) == set(meta.index)
panel = rd(g.parent / "panel-A-tips.tsv").set_index("tip")
aln = {
    r.id: np.frombuffer(bytes(r.seq), dtype="u1")
    for r in SeqIO.parse(sys.argv[2], "fasta")
}
assert len(aln) == 22 and all(len(v) == 291931 for v in aln.values())
nuc = a["base"]
seq = {}
for i, t in enumerate(tips):
    s = np.fromfile(ac / (t + ".seq"), dtype="u1")
    mask = a["mask"][:, i]
    assert (mask[s != nuc] != 1).all() and (mask[s == nuc] != 2).all()
    seq[t] = np.where(mask > 0, s, 0).astype("u1")
summary = rd(ac / "proof-identities.tsv").set_index("tip")
for t in tips:
    assert (seq[t] > 0).sum() == int(summary.loc[t, "bases"])
    assert ((seq[t] != nuc) & (seq[t] > 0)).sum() == int(summary.loc[t, "mismatches"])
aa = dict(zip(tips, a["called"].T))
core = {t: aln[panel.loc[t, "tree"]] for t in tips}
m = rd("mtr.tsv")
m = m[m.usable.astype(bool)]
assert len(m) == 1421


def codes(x):
    return np.array([0 if v == "-" else ord(v) for v in x], dtype="u1")


datasets = [
    ("Genome", nuc, seq),
    ("Core", aln["original"], core),
    ("Proteins", a["aa"], aa),
    ("Mtr", codes(m.aa), {t: codes(m[t]) for t in tips}),
]
rows = []
order = {"Alaska": 0, "Northeastern Siberia": 1, "Tibetan Plateau": 2}
pairlist = sorted(tips, key=lambda t: (order[meta.at[t, "region"]], t))
nt = np.isin(np.arange(256), list(b"ACGT"))
purine = np.isin(np.arange(256), list(b"AG"))
for metric, k, s in datasets:
    for a1, b1 in itertools.combinations(pairlist, 2):
        x, y = s[a1], s[b1]
        valid = (x > 0) & (y > 0) & (k > 0)
        if metric in ("Genome", "Core"):
            valid &= nt[x] & nt[y] & nt[k]
        count = int(valid.sum())
        if not count:
            continue
        for method, mat in (
            [(metric, None), ("Transversions", purine)]
            if metric == "Genome"
            else [(metric, None)]
        ):
            u, v, w = (k, x, y) if mat is None else (mat[k], mat[x], mat[y])
            da = int(((u != v) & valid).sum())
            db = int(((u != w) & valid).sum())
            ab = int(((v != w) & valid).sum())
            r1, r2 = [
                meta.at[t, "region"]
                .replace("Northeastern Siberia", "Siberia")
                .replace("Tibetan Plateau", "Tibet")
                for t in [a1, b1]
            ]
            rows.append(
                [
                    method,
                    a1,
                    b1,
                    r1 + " / " + r2,
                    count,
                    da,
                    db,
                    ab,
                    100 * (1 - da / count),
                    100 * (1 - db / count),
                    100 * (1 - ab / count),
                    100 * (ab - da) / count,
                    100 * (ab - db) / count,
                    100 * (ab - (da + db) / 2) / count,
                    da < ab and db < ab,
                    da == db == ab == 0,
                ]
            )
out = pd.DataFrame(
    rows,
    columns="metric A B pair n KapK_A_diff KapK_B_diff AB_diff KapK_A_pct KapK_B_pct AB_pct delta_A_pp delta_B_pp delta_mean_pp closer_to_both all_identical".split(),
)
out.to_csv("matched-triples.tsv", sep="\t", index=False)
stats = []
for label, keep in [
    ("all", tips),
    ("source", [t for t in tips if meta.at[t, "context"].startswith("Source")]),
    ("without_CH1", [t for t in tips if t != "CH1"]),
]:
    sub = out[out.A.isin(keep) & out.B.isin(keep)]
    for (metric, pair), v in sub.groupby(["metric", "pair"]):
        stats.append(
            [
                label,
                metric,
                pair,
                len(v),
                int(v.n.median()),
                *v[
                    [
                        "KapK_A_pct",
                        "KapK_B_pct",
                        "AB_pct",
                        "delta_A_pp",
                        "delta_B_pp",
                        "delta_mean_pp",
                    ]
                ].median(),
                int(v.closer_to_both.sum()),
                int((v.delta_mean_pp > 0).sum()),
                int(v.all_identical.sum()),
            ]
        )
q = pd.DataFrame(
    stats,
    columns="panel metric pair pairs median_sites KapK_A KapK_B A_B delta_A_pp delta_B_pp delta_mean_pp both mean_closer identical".split(),
)
q.to_csv("strata.tsv", sep="\t", index=False)
print(
    q[(q.panel == "all") & q.metric.isin(["Genome", "Mtr", "Core", "Proteins"])]
    .drop(columns=["panel", "delta_A_pp", "delta_B_pp"])
    .round(4)
    .to_string(index=False)
)
