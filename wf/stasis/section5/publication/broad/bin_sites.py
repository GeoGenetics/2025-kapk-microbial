"""Describe the two KapK tips on the exact protein alignment used for inference."""

import csv, sys
from pathlib import Path
from collections import Counter
from Bio import SeqIO

d = Path(sys.argv[1])
tags = [
    r["tip"]
    for r in csv.DictReader(open(d / "panel.tsv"), delimiter="\t")
    if r["source"] == "current"
]
modern = set(tags) - {"OUT", "bin_32", "bin_93"}
assert len(modern) == 19
aa = set("ACDEFGHIKLMNPQRSTVWY")


def alignment(path):
    records = {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}
    return sorted(records), list(
        zip(*(records[t] for t in sorted(records)), strict=True)
    )


keys, raw = alignment(d / "concat.faa")
tips, trim = alignment(d / "trimmed.faa")
assert keys == tips and len(keys) == 93


def match(a, b):
    i = -1
    for col in b:
        i = a.index(col, i + 1)
        yield i


left = list(match(raw, trim))
right = [len(raw) - 1 - i for i in match(raw[::-1], trim[::-1])][::-1]
markers = [
    r["marker"]
    for r in csv.DictReader(open(d / "blocks.tsv"), delimiter="\t")
    for _ in range(int(r["start"]), int(r["end"]) + 1)
]
assert len(markers) == len(raw)
n = Counter()
with (d / "figure" / "KapK-sites.tsv").open("w") as w:
    print(
        "position",
        "marker",
        "bin_32",
        "bin_93",
        "modern_called",
        "modern_matching_32",
        "modern_matching_93",
        "status",
        *sorted(modern),
        sep="\t",
        file=w,
    )
    for j, col in enumerate(trim):
        s = dict(zip(keys, col))
        x, y = s["bin_32"], s["bin_93"]
        obs = Counter(s[t] for t in modern if s[t] in aa)
        if x in aa and y in aa:
            status = (
                "different"
                if x != y
                else "same_also_modern"
                if obs[x]
                else "same_no_modern_match"
            )
        else:
            status = (
                "only_bin_32" if x in aa else "only_bin_93" if y in aa else "neither"
            )
        n[status] += 1
        if (
            status == "different"
            or (x in aa and not obs[x])
            or (y in aa and not obs[y])
        ):
            assert left[j] == right[j]
            print(
                j + 1,
                markers[left[j]],
                x,
                y,
                obs.total(),
                obs[x],
                obs[y],
                status,
                *(s[t] for t in sorted(modern)),
                sep="\t",
                file=w,
            )
print(dict(n))
