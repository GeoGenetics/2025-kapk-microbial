"""Measure marker overlap, tree agreement and missingness without transferring clock estimates."""

from pathlib import Path
from collections import Counter
import csv, sys, itertools
from Bio import Phylo, SeqIO

source, run, dest = map(Path, sys.argv[1:4])
dest.mkdir(exist_ok=True, parents=True)
panel = list(csv.DictReader(open(source / "panel.tsv"), delimiter="\t"))
focal = {r["tip"] for r in panel if r["source"] == "current"}
ids = {r["accession"]: r["tip"] for r in panel}
ids.update({"original": "bin_32", "long_unmerged": "bin_93"})
foc = Phylo.read(source / "focal.treefile", "newick")
for n in foc.get_terminals():
    n.name = ids[n.name]
assert len(focal) == 22 and {n.name for n in foc.get_terminals()} == focal
seq = {r.id: str(r.seq) for r in SeqIO.parse(run / "trimmed.faa", "fasta")}
excluded = {"bin_93"} if "--bin32-only" in sys.argv[4:] else set()
assert set(seq) == {r["tip"] for r in panel} - excluded
focal = focal - excluded
alphabet = set("ARNDCQEGHILKMFPSTWYV")

# A variable column needs two observed states. An informative one needs at
# least two observations of each of at least two states. Never score gaps.
with (dest / "Resolution.tsv").open("w") as stream:
    print(
        "subset",
        "genomes",
        "sites_called_in_at_least_two",
        "variable",
        "parsimony_informative",
        "called_in_all",
        "variable_complete",
        "informative_complete",
        file=stream,
        sep="\t",
    )
    for label, tips in [
        ("broad", set(seq)),
        ("clock_panel" if not excluded else "shared_tips", focal),
        ("ingroup", focal - {"OUT"}),
        ("modern_ingroup", focal - {"OUT", "bin_32", "bin_93"}),
    ]:
        counts = [0] * 6
        for column in zip(*(seq[t] for t in sorted(tips)), strict=True):
            obs = Counter(x for x in column if x in alphabet)
            if obs.total() < 2:
                continue
            variable = len(obs) > 1
            informative = sum(c >= 2 for c in obs.values()) >= 2
            for offset in [0, 3] if obs.total() == len(tips) else [0]:
                counts[offset] += 1
                counts[offset + 1] += variable
                counts[offset + 2] += informative
        print(label, len(tips), *counts, sep="\t", file=stream)


def dist(a, b, others=()):
    positions = zip(*(seq[j] for j in [a, b, *others]))
    n = d = 0
    for s in positions:
        if all(x in alphabet for x in s):
            n += 1
            d += int(s[0] != s[1])
    return n, d


with (dest / "Marker-pairs.tsv").open("w") as stream:
    print(
        "first",
        "second",
        "called_residues",
        "different",
        "percent_identical",
        file=stream,
        sep="\t",
    )
    for a, b in itertools.combinations(sorted(focal), 2):
        n, j = dist(a, b)
        assert n > 0
        print(a, b, n, j, round(100 * (1 - j / n), 5), file=stream, sep="\t")
if not excluded:
    with (dest / "Matched-sites.tsv").open("w") as stream:
        print(
            "third_genome",
            "shared_residues",
            "bin32_differences",
            "bin93_differences",
            "between_KapK",
            sep="\t",
            file=stream,
        )
        for x in sorted(focal - {"bin_32", "bin_93"}):
            n, a = dist(x, "bin_32", ["bin_93"])
            k, b = dist(x, "bin_93", ["bin_32"])
            h, c = dist("bin_32", "bin_93", [x])
            assert n == k == h and abs(a - b) <= c <= a + b
            print(x, n, a, b, c, sep="\t", file=stream)


def splits(t):
    """Project unrooted branches onto the focal taxa, preserving edge labels."""
    parts = {}
    for n in t.get_nonterminals():
        a = frozenset(t.name for t in n.get_terminals()) & focal
        b = frozenset(focal - a)
        if min(len(a), len(b)) < 2:
            continue
        side = min([a, b], key=lambda s: (len(s), sorted(s)))
        value = str(
            n.name
            if n.name is not None
            else n.confidence
            if n.confidence is not None
            else ""
        )
        parts.setdefault(side, []).append(value)
    return parts


nuc = splits(foc)
assert len(nuc) == len(focal) - 3
runs = [("FastTree", run / "checks/all/tree.nwk")]
if (run / "broad.iqtree").exists():
    assert "Total wall-clock time used" in (run / "broad.iqtree").read_text()
    runs.append(("IQ-TREE", run / "broad.treefile"))
with (dest / "Focal-splits.tsv").open("w") as f:
    print(
        "method",
        "tip_set",
        "nucleotide_support",
        "protein_support",
        "shared",
        file=f,
        sep="\t",
    )
    for method, path in runs:
        prot = splits(Phylo.read(path, "newick"))
        assert len(prot) == len(focal) - 3
        common = nuc.keys() & prot.keys()
        print(method, "shared focal splits", len(common), "of", len(nuc))
        if method == "IQ-TREE":
            # Use only one-to-one edges. Never pool supports if pruning has
            # projected several distinct branches onto one focal split.
            assert all(len(v) == 1 for v in prot.values())
            confident = set()
            for side, (label,) in prot.items():
                sh, uf = map(float, label.split("/"))
                if sh >= 80 and uf >= 95:
                    confident.add(side)
            print(
                "Strong protein splits",
                len(confident),
                "shared",
                len(confident & common),
            )
            print(
                "Strong protein splits absent in DNA tree",
                [
                    sorted(s)
                    for s in sorted(confident - common, key=lambda x: sorted(x))
                ],
            )
        for s in sorted(nuc.keys() | prot.keys(), key=lambda g: (len(g), sorted(g))):
            print(
                method,
                ",".join(sorted(s)),
                ",".join(nuc.get(s, [])),
                ",".join(prot.get(s, [])),
                int(s in common),
                file=f,
                sep="\t",
            )
