from pathlib import Path
import pandas as pd, numpy as np, sys

g = Path(sys.argv[1])
p = g.parent.parent / "identity22"
r = pd.read_csv(p / "reciprocal.tsv", sep="\t")
d = pd.read_csv(p / "directions.tsv", sep="\t")
q = pd.read_csv(g.parent / "identity_ordered.tsv", sep="\t", index_col=0)
meta = pd.read_csv("metadata.tsv", sep="\t").drop_duplicates("tip").set_index("tip")
x = pd.read_csv("matched-triples.tsv", sep="\t")
x = x[x.metric == "Genome"].copy()
r = r[
    r.a.isin(list(meta.index) + ["bin_32"]) & r.b.isin(list(meta.index) + ["bin_32"])
].copy()
assert len(r) == 190
d["key"] = ["_".join(sorted([a, b])) for a, b in zip(d.q, d.r)]
r["key"] = ["_".join(sorted([a, b])) for a, b in zip(r.a, r.b)]
r["bp"] = r.key.map(d.groupby("key").callable.mean())
assert np.allclose(r.NUCmer_identity, [q.at[u, v] for u, v in zip(r.a, r.b)])
r["timing"] = np.where(
    (r.a == "bin_32") | (r.b == "bin_32"), "KapK / modern", "modern / modern"
)
r.to_csv("direct.tsv", sep="\t", index=False)
print(
    r.groupby("timing")
    .agg(
        count=("key", "size"),
        median=("NUCmer_identity", "median"),
        bp=("bp", "median"),
        minimum=("bp", "min"),
        maximum=("bp", "max"),
    )
    .to_string()
)
print("other methods")
print(
    r.groupby("timing")[["skani_ANI", "FastANI_1k", "FastANI_3k"]]
    .agg(["count", "median"])
    .round(4)
    .to_string()
)
m = x.copy()
for col in ["A", "B"]:
    m[col + "direct"] = m[col].map(q.loc["bin_32"])
m["ABdirect"] = [q.at[u, v] for u, v in zip(m.A, m.B)]
m["closest"] = m[["Adirect", "Bdirect"]].min(axis=1) > m.ABdirect
m["region"] = m.pair.replace(
    {"Alaska / Tibet": "Arctic / Tibet", "Siberia / Tibet": "Arctic / Tibet"}
)
m.to_csv("comparative.tsv", sep="\t", index=False)
print(
    m.groupby("region")
    .agg(
        n=("A", "size"),
        shared_bp=("n", "median"),
        both=("closer_to_both", "sum"),
        mean=("delta_mean_pp", "median"),
        direct=("closest", "sum"),
    )
    .to_string()
)
for k, s in [
    ("all", m),
    ("Arctic", m[~m.pair.str.contains("Tibet")]),
    ("interregional", m[m.region.isin(["Arctic / Tibet", "Alaska / Siberia"])]),
    ("omitA04", m[(m.A != "A04") & (m.B != "A04")]),
]:
    print(
        k,
        len(s),
        s.n.median(),
        s.delta_mean_pp.median(),
        (s.delta_mean_pp > 0).sum(),
        s.closer_to_both.sum(),
        np.median((s.KapK_A_pct + s.KapK_B_pct) / 2),
        s.AB_pct.median(),
    )
print(
    "tip medians direct callable %",
    d[(d.q == "bin_32") & d.r.isin(meta.index)].callable_query.median(),
)
print(
    "polar",
    r.loc[(r.a == "bin_32") | (r.b == "bin_32"), ["a", "b", "NUCmer_identity", "bp"]]
    .sort_values("NUCmer_identity")
    .head(4),
)
