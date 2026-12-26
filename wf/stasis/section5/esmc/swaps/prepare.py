"""Generate reciprocal natural-state pairs, retaining a missing-data sensitivity."""

import pandas as pd, hashlib, json, sys
from pathlib import Path
from Bio import SeqIO

if not __debug__:
    raise ValueError("Run without -O")
eco, graph = map(Path, sys.argv[1:3])


def sha(s):
    return hashlib.sha256(s.encode()).hexdigest()


def read(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


calls = read(eco / "calls.tsv")
seq = json.loads((eco / "inputs.json").read_text())
anc = calls[calls.tip == "bin_32"]
assert len(anc) == 62 and len(seq) == 36
faa = {
    r.id: str(r.seq).rstrip("*")
    for r in SeqIO.parse(graph / "focal.faa", "fasta")
    if r.id in set(anc.id)
}
for r in anc.itertuples():
    s = faa[r.id]
    assert sha(s) == r.hash and s[r.offset - 1] == r.kapk and "X" in s
    seq[r.hash] = s
b = read(graph.parent / "across/full/boundaries.tsv")
bounds = set(zip(b.tip, b.gene32, b.pos32))
lens = (
    calls[(calls.tip == "A01") & calls.complete].groupby("protein").n.first().to_dict()
)
rows = []
inputs = {}
for (protein, gene, pos, ref), d in calls.groupby(["protein", "gene", "pos", "kapk"]):
    for alt in sorted(set(d.aa) - {ref}):
        carriers = d[d.aa == alt]
        for (tag, off), t in d[
            (d.complete | (d.tip == "bin_32")) & d.aa.isin([ref, alt])
        ].groupby(["hash", "offset"]):
            s = seq[tag]
            idx = off - 1
            assert (
                sha(s) == tag
                and set(t.aa) == {s[idx]}
                and s[idx] in (ref, alt)
                and ref != alt
            )
            a = s[:idx] + ref + s[idx + 1 :]
            v = s[:idx] + alt + s[idx + 1 :]
            assert sum(x != y for x, y in zip(a, v)) == 1
            inputs[sha(a)] = a
            inputs[sha(v)] = v
            is_anc = "bin_32" in set(t.tip)
            clean = sorted(tip for tip in t.tip if (tip, gene, pos) not in bounds)
            kind = (
                "KapK_X"
                if is_anc
                else (
                    "matched"
                    if len(s) == lens[protein] and pos == off and clean
                    else "other_prediction"
                )
            )
            assert ("X" in s) == is_anc
            rows.append(
                dict(
                    protein=protein,
                    gene=gene,
                    pos=pos,
                    ref=ref,
                    alt=alt,
                    alt_tips=",".join(sorted(carriers.tip)),
                    alt_nonboundary=",".join(
                        sorted(
                            tip
                            for tip in carriers.tip
                            if (tip, gene, pos) not in bounds
                        )
                    ),
                    background=tag,
                    tips=",".join(sorted(t.tip)),
                    length=len(s),
                    offset=off,
                    native=s[idx],
                    direction="forward" if s[idx] == ref else "reverse",
                    subset=kind,
                    missing=s.count("X"),
                    near_X=min(
                        [abs(j - idx) for j, c in enumerate(s) if c == "X"], default=-1
                    ),
                    a=sha(a),
                    b=sha(v),
                )
            )
z = pd.DataFrame(rows)
assert len(z[["protein", "pos"]].drop_duplicates()) == 62
assert set(seq) <= set(inputs)
z.to_csv("pairs.tsv", sep="\t", index=False)
Path("sequences.json").write_text(json.dumps(inputs, sort_keys=True))
print(
    "unique sequences",
    len(inputs),
    "rows",
    len(z),
    "comparisons",
    len(z.drop_duplicates(["protein", "pos", "alt"])),
)
print(z.groupby(["subset", "direction"]).size())
