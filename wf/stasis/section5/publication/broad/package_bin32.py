"""Package the independently inferred primary-genome phylogeny for editorial review."""

import csv, hashlib, shutil, sys
from pathlib import Path
import fitz
from Bio import Phylo
from PIL import Image

code = Path(__file__).parent
run, out = map(Path, sys.argv[1:])


def read(f):
    return list(csv.DictReader(f.open(), delimiter="\t"))


def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


fig = run / "figure"
panel = read(run / "panel.tsv")
labels = read(code / "biomes.tsv")
assert len(panel) == len(labels) == 92
assert [r["tip"] for r in panel] == [r["tip"] for r in labels]
tree = Phylo.read(run / "broad.treefile", "newick")
tips = {t.name for t in tree.get_terminals()}
assert tips == {r["tip"] for r in panel} and "bin_32" in tips and "bin_93" not in tips
assert "Total wall-clock time used" in (run / "broad.iqtree").read_text()
groups = {
    s["split"]: s for s in read(fig / "Support.tsv") if s["analysis"] == "IQ-TREE"
}
for key, count in [
    ("focal", 20),
    ("focal_plus_GCA963719035", 21),
    ("external_root", 6),
]:
    record = groups[key]
    assert (
        int(record["expected"]) == int(record["observed"]) == count
        and not record["additional"]
    ), record


def support(k):
    a, b = groups[k]["support"].split("/")
    return f"SH-aLRT {a}%, ultrafast bootstrap {b}%"


info = {r["subset"]: r for r in read(fig / "Resolution.tsv")}
cov = next(r for r in read(run / "coverage.tsv") if r["tip"] == "bin_32")
n = int(cov["total_aa"])
assert n == 5634 and int(cov["called_aa"]) == 5202
assert (
    info["ingroup"]["genomes"] == "20"
    and info["ingroup"]["parsimony_informative"] == "24"
)
ncommon = sum(
    r["method"] == "IQ-TREE" and r["shared"] == "1"
    for r in read(fig / "Focal-splits.tsv")
)
with fitz.open(fig / "Marker-tree.pdf") as doc:
    text = doc[0].get_text()
    assert len(doc) == 1 and "bin_93" not in text and "preliminary" not in text
    assert all(
        v in text
        for v in [
            "Source habitat",
            "Called sites",
            "SH-aLRT",
            "UFBoot",
            "Incubation",
            "Mesocosm",
        ]
    )
    for row in labels:
        assert row["accession"] in text and row["habitat"] in text, row
with Image.open(fig / "Marker-tree.png") as png:
    assert png.width >= 4250 and png.height >= 6090 and min(png.info["dpi"]) > 599
    png.verify()
legend = f"""**Phylogenetic placement and source habitats of the Kap København Methanoflorens genome and its relatives.** The maximum-likelihood tree includes the primary Kap København genome (bin_32, red square), 19 modern ingroup genomes (blue circles), the outgroup of the focal nucleotide analysis (purple circle) and 71 additional references. We inferred the tree from 5,634 aligned amino acid positions in 34 marker proteins with IQ-TREE under LG+F+R10. The root is drawn on the branch separating the six external reference genomes at the bottom. Dots mark branches with SH-aLRT support ≥80% and ultrafast bootstrap support ≥95% (1,000 replicates each). The scale gives substitutions per amino acid site. Bars show the percentage of positions with an unambiguous residue in each genome.

Habitat labels describe the source material recorded for each genome. Blue marks tundra, active-layer or permafrost sources, green wetland or peat sources, purple aquatic sources, brown other soils or engineered systems, grey other sediments and red the Kap København deposit. Asterisks mark soil or peat incubations and daggers mark wet sedge mesocosms in the focal panel. The double dagger marks the Chersky floodplain sample, for which the treatment was unassigned. The labels describe the samples and do not establish the habitat preference of individual organisms.

The primary Kap København genome grouped with the 19 modern ingroup genomes ({support("focal")}). GCA963719035 was sister to this group ({support("focal_plus_GCA963719035")}). Only 24 positions were parsimony-informative within the ingroup. This analysis assesses broad placement. The separate conditional dating analysis includes both Kap København genomes.
"""
out.mkdir(exist_ok=True, parents=True)
assert not any(out.iterdir()), "Use an empty output directory"
(out / "figure").mkdir()
for f in [
    "panel.tsv",
    "marker-hits.tsv",
    "marker-occupancy.tsv",
    "blocks.tsv",
    "coverage.tsv",
    "concat.faa",
    "trimmed.faa",
    "broad.treefile",
    "broad.contree",
    "broad.iqtree",
    "broad.log",
    "broad.splits.nex",
]:
    shutil.copyfile(run / f, out / f)
shutil.copytree(run / "checks", out / "checks")
for name in [
    "Support.tsv",
    "Focal-splits.tsv",
    "Resolution.tsv",
    "Marker-pairs.tsv",
    "Marker-tree.pdf",
    "Marker-tree.png",
    "Preview.png",
]:
    shutil.copyfile(fig / name, out / "figure" / name)
for f in ["biomes.tsv", "Bin32.md"]:
    shutil.copyfile(code / f, out / f)
(out / "figure/Legend.md").write_text(legend)
(out / "Review.txt").write_text(
    f"bin_32 calls: 5,202/5,634. Protein and nucleotide trees share {ncommon}/18 internal splits on their 21 common tips. See Focal-splits.tsv for projected support. Some branches of the original nucleotide tree project to the same split after exclusion. Their support values are retained separately. Context only. No recalibration.\n"
)
with (out / "SHA256SUMS").open("w") as w:
    for f in sorted(out.rglob("*")):
        if f.is_file() and f.name != "SHA256SUMS":
            print(digest(f), f.relative_to(out), sep="  ", file=w)
print(legend.splitlines()[-1])
print((out / "Review.txt").read_text())
