"""Reproduce the Section 5 minbit filter and MCL edge weights."""

from pathlib import Path

self_bits = {}
with open("all.tsv") as matches:
    for line in matches:
        a, b, *fields = line.split()
        if a == b:
            self_bits[a] = float(fields[-1])

# A self-loop retains singleton proteins. MCL weights are percent identity.
with open("U.diamond", "w") as hits, open("U.abc", "w") as graph:
    for row in Path("focal.genes").read_text().splitlines():
        gene = row.split("\t")[0]
        print(gene, gene, 1, sep="\t", file=graph)
    with open("all.tsv") as matches:
        for line in matches:
            a, b, *fields = line.split()
            if a not in self_bits or b not in self_bits:
                continue
            minbit = float(fields[-1]) / min(self_bits[a], self_bits[b])
            if minbit >= 0.5:
                hits.write(line)
                if a != b:
                    print(a, b, fields[0], sep="\t", file=graph)
