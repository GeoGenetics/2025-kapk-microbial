"""Sensitivity to protein length and residue offset using A01 as a complete modern comparator."""

from pathlib import Path
import pandas as pd, numpy as np, sys

if not __debug__:
    raise ValueError("Run without -O")
root = Path(sys.argv[1])


def read(k):
    return pd.read_csv(root / (k + ".tsv"), sep="\t", keep_default_na=False)


y = np.load(root / "sae.npz")["features"]
encoded = read("encoded")
q = read("calls")
x = q[(q.tip != "bin_32") & q.complete].merge(
    encoded.assign(row=encoded.index),
    on=["hash", "aa", "offset"],
    validate="m:1",
    how="left",
)
assert x.row.notna().all() and len(x) == 875
c = read("contrasts")
lengths = x[x.tip == "A01"].groupby("protein").n
assert lengths.nunique().max() == 1
ok = (x.n == x.protein.map(lengths.first())) & (x.pos == x.offset)
sets = {
    "all_predictions": x,
    "matched_length_offset": x[ok],
    "matched_without_TP1_TP2": x[ok & ~x.tip.isin(["TP1", "TP2"])],
    "matched_without_TP1_TP2_CH1_A08": x[
        ok & ~x.tip.isin(["TP1", "TP2", "CH1", "A08"])
    ],
}
out = []
for case, df in sets.items():
    for r in c.itertuples():
        d = df[(df.protein == r.protein) & (df.gene == r.gene) & (df.pos == r.pos)]
        a = y[d[d.aa == r.kapk].row.unique()]
        b = y[d[d.aa == r.alt].row.unique()]
        info = dict(
            case=case,
            protein=r.protein,
            pos=r.pos,
            kapk=r.kapk,
            alt=r.alt,
            match=len(a),
            other=len(b),
            eligible=min(len(a), len(b)) >= 2,
            alternative_tips=",".join(sorted(d[d.aa == r.alt].tip.unique())),
        )
        if len(a) and len(b):
            dif = b.mean(0) - a.mean(0)
            w = int(abs(dif).argmax())
            pair = b[:, None] - a[None, :]
            same = (abs(pair).argmax(2) == w).all() and (
                pair[:, :, w] * dif[w] > 0
            ).all()
            info.update(leading=w, difference=dif[w], consistent=bool(same))
            if case == "all_predictions":
                assert (
                    w == r.feature
                    and same == r.stable
                    and info["eligible"] == r.multiple_both
                )
        out.append(info)
res = pd.DataFrame(out)
res.to_csv(sys.argv[2], sep="\t", index=False)
for case in sets:
    t = res[res.case == case]
    r = t[t.eligible & (t.consistent == True)]
    print(
        case,
        t.leading.notna().sum(),
        t.eligible.sum(),
        len(r),
        r[["protein", "pos", "leading"]].values.tolist(),
    )
