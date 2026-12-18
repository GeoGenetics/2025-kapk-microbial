import os, sys, csv, hashlib


def fasta(path):
    for t in open(path).read().split(">")[1:]:
        header, *s = t.strip().split("\n")
        yield header, "".join(s).rstrip("*")


label = sys.argv[1]
samples = [
    r["index"]
    for r in csv.DictReader(open("catalog.tsv"), delimiter="\t")
    if (label == "focal") == (r["group"] in ("KapK", "modern19"))
]
with open(label + ".faa", "w") as f, open(label + ".genes", "w") as g, open(
    label + ".dna", "w"
) as d:
    for n in samples:
        gn = "G" + n
        nums = {}
        for j, (k, s) in enumerate(fasta("inputs/" + n + ".fa")):
            t = k.split()[0]
            nums[t] = j
            print(">" + gn + "_" + str(j), s, sep="\n", file=d)
        for i, (k, s) in enumerate(fasta("calls/" + n + ".faa")):
            desc, a, b, direction, other = k.split(" # ")
            contig = desc.rsplit("_", 1)[0]
            ct = nums[contig]
            tag = gn + "_" + str(i)
            assert int(b) - int(a) + 1 in [len(s) * 3, len(s) * 3 + 3]
            print(
                tag,
                gn,
                i,
                ct,
                contig,
                a,
                b,
                direction,
                other.split("partial=")[1][:2],
                desc,
                len(s),
                sep="\t",
                file=g,
            )
            print(">" + tag, s, sep="\n", file=f)
