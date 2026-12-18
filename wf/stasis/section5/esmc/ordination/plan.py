"""Plan full naturally occurring protein contrasts and both additive counterfactuals."""

import itertools, json, pandas as pd, hashlib
from pathlib import Path

if not __debug__:
    raise ValueError("Run without -O")
s = json.load(open("../sequences.json"))
z = pd.read_csv("../pairs.tsv", sep="\t")
mat = z[z.subset == "matched"].drop_duplicates(["protein", "background"])
c = pd.read_csv("../../corrected/calls.tsv", sep="\t")
rows = []
new = {}


def changed(a, b, i):
    seq = a[:i] + b[i] + a[i + 1 :]
    h = hashlib.sha256(seq.encode()).hexdigest()
    if h not in s:
        new[h] = seq
    return h


for p, t in mat.groupby("protein"):
    for u, v in itertools.combinations(sorted(t.background), 2):
        a, b = s[u], s[v]
        ix = [i for i in range(len(a)) if a[i] != b[i]]
        assert len(a) == len(b) and "X" not in a + b
        if len(ix) < 2:
            continue
        tips = lambda h: ",".join(sorted(c[c.hash == h].tip.unique()))
        observed = set(z[z.protein == p].pos)
        rows.append(
            dict(
                protein=p,
                left=u,
                right=v,
                left_tips=tips(u),
                right_tips=tips(v),
                n=len(ix),
                positions=",".join(str(i + 1) for i in ix),
                n_focal=len({i + 1 for i in ix} & observed),
                fwd=",".join(changed(a, b, i) for i in ix),
                rev=",".join(changed(b, a, i) for i in ix),
            )
        )
pd.DataFrame(rows).to_csv("combinations.tsv", sep="\t", index=False)
Path("additional.json").write_text(json.dumps(new, sort_keys=True))
print("missing", len(new), "pairs", len(rows))
print(
    pd.DataFrame(rows)
    .groupby("protein")
    .agg({"n": ["size", "min", "max"], "n_focal": "sum"})
)
natural = json.loads(Path("../../corrected/inputs.json").read_text())
controls = {tag: natural[tag] for tag in sorted(natural)[:3]}
assert not set(controls).intersection(new)
Path("sequences.json").write_text(json.dumps({**new, **controls}, sort_keys=True))
