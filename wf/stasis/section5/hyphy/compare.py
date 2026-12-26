"""Cross-check HyPhy JSON against the ESM-C comparisons in bin_32 coordinates."""

import csv, json, sys, hashlib
from pathlib import Path
from Bio import SeqIO
from scipy.stats import false_discovery_control

if not __debug__:
    raise RuntimeError("Run without -O")
root, eco, output = map(Path, sys.argv[1:])


def table(file):
    with file.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


manifest = Path(__file__).parent.parent / "esmc" / "inputs.sha256"
hashes = {
    name: sha
    for sha, name in (line.split() for line in manifest.read_text().splitlines())
}
if hashlib.sha256(eco.read_bytes()).hexdigest() != hashes["contrasts.tsv"]:
    raise ValueError("Use the audited Atlas layer-60 contrasts.tsv")
genes = {r["gene"]: r for r in table(root / "HyPhy.tsv")}


def result(g, method):
    d = json.loads((root / "results" / g / method / "result.json").read_text())
    assert d["input"]["number of sites"] == int(genes[g]["codons"])
    return d


busted = {
    g: result(g, "busted")["test results"]["p-value"]
    for g in genes
    if genes[g]["BUSTED_p"]
}
assert len(busted) == 9
for g, q in zip(busted, false_discovery_control(list(busted.values()))):
    assert abs(q - float(genes[g]["BUSTED_q"])) < 1e-10
fel = {g: result(g, "fel")["MLE"]["content"]["0"] for g in genes}
sites = table(root / "FEL-sites.tsv")
assert len(sites) == sum(map(len, fel.values())) == 1974
pvals = [fel[r["gene"]][int(r["codon"]) - 1][4] for r in sites]
for s, p, q in zip(sites, pvals, false_discovery_control(pvals)):
    assert abs(p - float(s["p"])) < 1e-10 and abs(q - float(s["q_all"])) < 1e-10
lookup = {(r["gene"], r["position"]): r for r in sites}
assert len(lookup) == len(sites)
seq = {
    g: {
        x.id: str(x.seq.translate())
        for x in SeqIO.parse(root / "aln" / (g + ".fa"), "fasta")
    }
    for g in genes
}
out = []
for x in table(eco):
    g = x["protein"]
    r = lookup.get((g, x["pos"]))
    y = dict(
        protein=g,
        bin32_position=x["pos"],
        bin32_state=x["kapk"],
        modern_alternative=x["alt"],
        distinct_matching=x["n_seq_match"],
        distinct_alternative=x["n_seq_alt"],
        consistent_across_multiple_backgrounds=x["multiple_both"]
        == x["stable"]
        == "True",
        feature_id=x["feature"],
        catalogue_label=x["label"],
        predicted_secondary_structure=x["SSE"],
        local_pLDDT=x["pLDDT"],
        BUSTED_gene_q=genes[g]["BUSTED_q"],
        FEL_codon="",
        FEL_states="",
        FEL_p="",
        FEL_q="",
        comparison="absent from complete alignment",
    )
    if r:
        k = int(r["codon"]) - 1
        assert seq[g]["bin_32"][k] == r["residue"] == x["kapk"]
        states = {v[k] for v in seq[g].values()}
        y.update(
            FEL_codon=k + 1,
            FEL_states=",".join(sorted(states)),
            FEL_p=r["p"],
            FEL_q=r["q_all"],
            comparison=(
                "both states retained"
                if x["alt"] in states
                else "alternative not retained"
            ),
        )
    out.append(y)
assert len(out) == 50
with output.open("w") as f:
    w = csv.DictWriter(f, fieldnames=out[0], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)
for r in out:
    if r["consistent_across_multiple_backgrounds"]:
        print(r["protein"], r["bin32_position"], r["comparison"], r["FEL_q"])
