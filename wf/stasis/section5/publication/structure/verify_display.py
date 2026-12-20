"""Reconcile the published PDB, query, coding triplet and site table without trusting renderer flags."""

from pathlib import Path
import csv, sys, json, hashlib
import numpy as np
from Bio.Seq import Seq
from Bio.SeqUtils import seq1
from Bio import SeqIO
from Bio.Align import PairwiseAligner

d, archive, sources = map(Path, sys.argv[1:])


def table(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


queries = json.load(open(d / "queries.json"))
calls = table(d / "Figure-sites.tsv")
assert len(calls) == 74
mapped = table(d / "Highlighted-residues.tsv")
markers = table(d / "Highlights.tsv")
modern = ["A%02d" % i for i in range(1, 17)] + ["TP1", "TP2", "CH1"]


def key(r):
    return r["group"], int(r["pos"])


cs = {key(r): r for r in calls}
assert len(mapped) == len(markers) == len({key(r) for r in mapped}) == 62
assert (
    {key(r) for r in mapped}
    == {key(r) for r in calls if r["group"] not in ["aIF1A", "Mch"]}
    == {(r["protein"], int(r["pos"])) for r in markers}
)
predictions = table(d / "models.tsv")
for mod, sub in [("Mtr8", list("EDCBAFGH")), ("TyrRS", ["TyrRS"]), ("MCM", ["MCM"])]:
    pdb = d / ("bin32-" + mod + ".pdb")
    ranks = [
        v
        for v in predictions
        if v["model"] == mod and v["source"] == "consensus" and v["rank"] == "1"
    ]
    assert len(ranks) == 1 and sha(pdb) == ranks[0]["sha256"] == sha(
        archive / ranks[0]["pdb"]
    )
    assert {r["sha256"] for r in markers if r["model"] == mod} == {sha(pdb)}
    xyz = {}
    for line in pdb.read_text().splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            k = (line[21], int(line[22:26]))
            assert k not in xyz
            xyz[k] = (
                seq1(line[17:20]),
                np.array([float(line[i : i + 8]) for i in [30, 38, 46]]),
                float(line[60:66]),
            )
    assert len(xyz) == sum(len(queries["consensus"][g]) for g in sub)
    ns = 0
    for ch, g in zip("ABCDEFGH", sub):
        q = queries["consensus"][g]
        assert "".join(xyz[ch, i + 1][0] for i in range(len(q))) == q
        assert len(q) == len(queries["assembly"][g])
        for r in [r for r in mapped if r["protein"] == g]:
            i = int(r["pos"])
            v = cs[key(r)]
            aa, pt, b = xyz[ch, i]
            assert (
                r["chain"] == ch and r["codon"] == v["codon"] and r["gene"] == v["gene"]
            )
            assert int(v["left_bp"]) == int(r["start"]) and int(v["right_bp"]) == int(
                r["end"]
            )
            assert (
                aa
                == v["aa"]
                == r["aa"]
                == str(Seq(r["codon"]).translate(table=11))
                == queries["assembly"][g][i - 1]
            )
            assert np.allclose(
                pt, [float(r["Cartn_" + ax]) for ax in "xyz"], atol=0.0001
            )
            assert abs(float(r["pLDDT"]) - b) < 0.02
            assert int(v["different"]) == sum(v[t] not in ("-", aa) for t in modern) > 0
            ns += 1
    print(mod, len(xyz), ns, "sequence and displayed sites verified")
# Independently locate the corresponding 119_50 coding segment in the second source contig.
refs = {r.id: str(r.seq) for r in SeqIO.parse(sources, "fasta")}
gene = refs["k141_72789"][18224 : 18224 + 343 * 3]
other = refs["k141_1411"]
assert len(other) == 517
aligner = PairwiseAligner(
    mode="local",
    match_score=2,
    mismatch_score=-3,
    open_gap_score=-8,
    extend_gap_score=-1,
)
seqs = [other, str(Seq(other).reverse_complement())]
winner = max(seqs, key=lambda q: aligner.score(gene, q))
aln = aligner.align(gene, winner)
assert len(aln) == 1
links = dict(zip(*aln[0].indices))
positions = []
for v in calls:
    if v["group"] != "TyrRS" or int(v["matches"]) != 0:
        continue
    i = int(v["pos"])
    ix = [links[k] for k in range(3 * i - 3, 3 * i)]
    assert ix[0] >= 0 and ix == list(range(ix[0], ix[0] + 3))
    alt = str(Seq(winner[ix[0] : ix[0] + 3]).translate(table=11))
    assert str(Seq(gene[3 * i - 3 : 3 * i]).translate(table=11)) == v["aa"] != alt
    assert {v[t] for t in modern} - {"-"} == {alt} and sum(
        v[t] == alt for t in modern
    ) == 17
    positions.append(i)
    print("TyrRS", i, v["aa"], alt, "k141_1411 and 17 called modern genomes")
assert sorted(positions) == [298, 309, 331, 339, 341, 342]
