"""Compare the alignment and outgroup-rooted bipartitions with every BEAST input and sampled tree."""

import io, re, sys, zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from Bio import Phylo, SeqIO

root = Path(sys.argv[1])
if not __debug__:
    raise RuntimeError("Run without -O")
seq = {r.id: str(r.seq) for r in SeqIO.parse(root / "Uboth.fa", "fasta")}
assert len(seq) == 22 and {len(s) for s in seq.values()} == {291931}
ref = Phylo.read(root / "Uboth.treefile", "newick")
ref.root_with_outgroup("outgroup_GCA963719035")


def clades(tree, names=None):
    tips = [n.name for n in tree.get_terminals()]
    translate = names or dict(zip(tips, tips))
    assert len(tips) == 22 and {translate[k] for k in tips} == seq.keys()
    return {
        frozenset(translate[n.name] for n in node.get_terminals())
        for node in tree.get_nonterminals()
    }


expected = clades(ref)
assert len(expected) == 21
strip = re.compile(rb"\[.*?\]|:[+\-\d.eE]+")
count = 0
with zipfile.ZipFile(root / "BEAST2-22tips-local.zip") as archive:
    dirs = [n[:-9] for n in archive.namelist() if n.endswith("/model.xml")]
    assert len(dirs) == 64
    for folder in dirs:
        xml = ET.fromstring(archive.read(folder + "model.xml"))
        assert {
            n.get("taxon"): n.get("value") for n in xml.iter("sequence")
        } == seq, folder
        assert (
            clades(Phylo.read(io.StringIO(xml.find(".//init").get("newick")), "newick"))
            == expected
        ), folder
        with archive.open(folder + "sample.trees") as f:
            names = {}
            shapes = set()
            samples = 0
            for line in f:
                if line.startswith(b"tree STATE_"):
                    samples += 1
                    shape = strip.sub(b"", line[line.index(b"(") :].strip())
                    if shape not in shapes:
                        assert (
                            clades(
                                Phylo.read(io.StringIO(shape.decode()), "newick"), names
                            )
                            == expected
                        ), folder
                        shapes.add(shape)
                elif not samples and line.strip()[:1].isdigit():
                    key, tax = line.strip().rstrip(b",;").decode().split()
                    names[key] = tax
            want = (
                (12001 if "-data-" in folder else 6001)
                if folder.startswith("fixed/")
                else (10001 if "-data-" in folder else 4001)
            )
            assert samples == want, (folder, samples)
            count += samples
print(
    "Verified",
    len(dirs),
    "alignments and rooted starting trees and",
    count,
    "sampled trees",
)
