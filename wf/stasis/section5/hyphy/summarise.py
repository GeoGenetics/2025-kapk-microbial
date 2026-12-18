from pathlib import Path
import pandas as pd, numpy as np, json
from scipy.stats import false_discovery_control as bh

cases = pd.read_csv("aln/cases.tsv", sep="\t")
coords = pd.read_csv("aln/coordinates.tsv", sep="\t")


def read(g, m):
    path = Path("direct" if m == "gard" else "results") / g / m
    assert (path / "done").exists()
    d = json.loads((path / "result.json").read_text())
    assert len(d["input"]) > 0
    return d


rows = []
sites = []
for r in cases.itertuples():
    g = r.gene
    d = read(g, "fel")
    assert (
        d["input"]["number of sequences"] == r.tips
        and d["input"]["number of sites"] == r.codons
    )
    omega = list(d["fits"]["Global MG94xREV"]["Rate Distributions"].values())[0][0][0]
    q = coords[coords.gene == g].copy()
    vals = np.array(d["MLE"]["content"]["0"])
    assert vals.shape == (r.codons, 6)
    q["alpha"] = vals[:, 0]
    q["beta"] = vals[:, 1]
    q["p"] = vals[:, 4]
    assert ((q.p >= 0) & (q.p <= 1)).all()
    q["direction"] = np.where(
        q.alpha > q.beta, "lower dN", np.where(q.alpha < q.beta, "higher dN", "equal")
    )
    sites.append(q)
    row = dict(
        gene=g,
        tips=r.tips,
        distinct_DNA=r.haplotypes,
        codons=r.codons,
        variable_codons=r.var_codons,
        different_AA=r.var_aa,
        informative_nt=r.informative_nt,
        omega_descriptive=omega,
    )
    if r.var_aa:
        b = read(g, "busted")
        assert (
            b["input"]["number of sequences"] == r.tips
            and b["input"]["number of sites"] == r.codons
        )
        row["BUSTED_p"] = b["test results"]["p-value"]
    if r.informative_nt >= 2:
        a = read(g, "gard")
        row["GARD_parts"] = len(a["breakpointData"])
        row["GARD_gain"] = a["baselineScore"] - a["bestModelAICc"]
        row["GARD_tree_gain"] = a["singleTreeAICc"] - a["bestModelAICc"]
    rows.append(row)
df = pd.DataFrame(rows)
mask = df.BUSTED_p.notna()
df.loc[mask, "BUSTED_q"] = bh(df.loc[mask, "BUSTED_p"])
st = pd.concat(sites, ignore_index=True)
st["q_all"] = bh(st.p)
st["q_variable"] = np.nan
chosen = st.variable == 1
st.loc[chosen, "q_variable"] = bh(st.loc[chosen, "p"])
assert len(st) == cases.codons.sum() and mask.sum() == 9
st.to_csv("FEL-sites.tsv", sep="\t", index=False)
df.to_csv("HyPhy.tsv", sep="\t", index=False)
print(
    df[["gene", "omega_descriptive", "BUSTED_p", "BUSTED_q", "GARD_parts"]]
    .round(5)
    .to_string(index=False)
)
print(
    "total",
    len(st),
    "variable",
    sum(chosen),
    "FEL global q<.05",
    sum(st.q_all < 0.05),
    "q_variable<.05",
    sum(st.q_variable < 0.05),
)
print(st.nsmallest(2, "p").to_string(index=False))
print("lowest higher dN P", st.loc[st.beta > st.alpha, "p"].min())
