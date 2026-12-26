import csv, json
from pathlib import Path
from Bio.Seq import Seq
from collections import defaultdict

a = Path("../plot")
rows = list(csv.DictReader(open("codons.tsv"), delimiter="\t"))
full = json.load(open("chains.json"))
for r in csv.DictReader(open(a / "projection.tsv"), delimiter="\t"):
    if r["model"] != "CE":
        full[r["model"]] = full.get(r["model"], "") + r["template_aa"]
assert list(full)[:8] == list("EDCBAFGH")
out = {}
for tag, column in [("consensus", "unmasked"), ("assembly", "raw")]:
    seqs = defaultdict(str)
    for r in rows:
        codon = r[column]
        assert all(u == v or u == "N" for u, v in zip(r["codon"], codon))
        aa = str(Seq(codon).translate(table=11))
        if r["pos"] == "1" and codon in ["TTG", "ATG", "GTG"]:
            aa = "M"
        assert aa in "ACDEFGHIKLMNPQRSTVWY" and (aa == r["aa"] or r["aa"] == "X")
        seqs[r["protein"]] += aa
    assert list(seqs) == list("EDCBAFGH") + ["TyrRS", "MCM"]
    out[tag] = seqs
    Path("Mtr8_" + tag + ".fasta").write_text(
        ">bin32_Mtr8_" + tag + "\n" + ":".join(seqs[i] for i in "EDCBAFGH") + "\n"
    )
    print(
        tag,
        [(k, len(v), sum(x != y for x, y in zip(v, full[k]))) for k, v in seqs.items()],
    )
Path("single.fasta").write_text(
    "".join(
        f">bin32_{name}_{tag}\n{seqs[name]}\n"
        for name in ["TyrRS", "MCM"]
        for tag, seqs in out.items()
    )
)
Path("queries.json").write_text(json.dumps(out, indent=2))
