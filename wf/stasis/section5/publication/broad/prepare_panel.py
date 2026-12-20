"""Assemble the versioned panel from the archived genomes and the focal genome manifest."""

from pathlib import Path
import argparse, csv, hashlib, shutil

parser = argparse.ArgumentParser()
for arg in ("legacy", "focal", "profiles", "nucleotide_tree", "output"):
    parser.add_argument(arg, type=Path)
args = parser.parse_args()
p, F, D = args.legacy, args.focal, args.output
D.mkdir(parents=True, exist_ok=False)
(D / "markers").mkdir()
(D / "genomes").mkdir()
shutil.copyfile(args.nucleotide_tree, D / "focal.treefile")
names = [
    l.split()[1]
    for l in (p / "07_concatenated/partitions.txt").read_text().splitlines()
    if l.strip()
]
assert len(set(names)) == len(names) == 38
for name in names:
    f = args.profiles / (name + ".hmm")
    assert f.is_file(), f
    shutil.copyfile(f, D / "markers" / f.name)
rows = list(csv.DictReader(open(F / "QC.tsv"), delimiter="\t"))
files = (F / "genomes.list").read_text().splitlines()
assert len(rows) == len(files) == 22


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


excluded = set()
with open(D / "panel.tsv", "w") as w:
    print("tip", "accession", "source", "sha256", sep="\t", file=w)
    for r, f in zip(rows, files):
        f = F / f
        assert sha(Path(f)) == r["sha256"]
        excluded.add(r["genome"].removeprefix("outgroup_"))
        shutil.copyfile(f, D / "genomes" / (r["tip"] + ".fna"))
        print(r["tip"], r["genome"], "current", r["sha256"], sep="\t", file=w)
    old = [
        f
        for f in sorted((p / "01_genomes").glob("*.fna"))
        if f.stem.startswith(("GCA", "GCF", "NAY", "SOIL"))
    ]
    assert len(old) == 76
    print("Replaced", sorted(excluded & {f.stem for f in old}))
    for f in old:
        if f.stem in excluded:
            continue
        shutil.copyfile(f, D / "genomes" / f.name)
        print(f.stem, f.stem, "reference", sha(f), sep="\t", file=w)
assert len(list((D / "genomes").glob("*.fna"))) == 93
files = [
    D / "panel.tsv",
    D / "focal.treefile",
    *sorted((D / "markers").glob("*.hmm")),
    *sorted((D / "genomes").glob("*.fna")),
]
with (D / "SHA256SUMS").open("w") as w:
    for f in files:
        print(sha(f), f.relative_to(D), sep="  ", file=w)
assert (D / "SHA256SUMS").read_bytes() == Path(__file__).with_name(
    "inputs.sha256"
).read_bytes(), "The source panel differs from the publication panel."
