"""Cross-check the genomes, clock, gene clusters and figure inputs before rebuilding the results."""

import csv
import hashlib
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run without -O")

root = Path(sys.argv[1])
code = Path(__file__).resolve().parent.parent
plot = root / "figure7/plot"
graph = root / "expected/graph"


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def unique(path, key, value, count):
    data = rows(path)
    result = {r[key]: r[value] for r in data}
    assert len(result) == len(data) == count, path
    return result


def check(directory, manifest):
    for line in manifest.read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        with (directory / name).open("rb") as stream:
            assert hashlib.file_digest(stream, "sha256").hexdigest() == digest, name


panel = unique(plot / "panel-A-tips.tsv", "tip", "sequence_sha256", 21)
assert panel == unique(code / "pangenome/catalog.tsv", "tip", "file_sha256", 21)
for tip, digest in panel.items():
    genome = root / "pangenome/genomes" / (tip + ".fa")
    assert hashlib.sha256(genome.read_bytes()).hexdigest() == digest, tip
check(root / "pangenome", code / "pangenome/engine.sha256")
check(graph, code / "pangenome/expected.sha256")
assert unique(graph / "ring.tsv", "name", "modern", 2079) == unique(
    plot / "ordered-genes.tsv", "name", "modern", 2079
)
assert rows(graph / "mtr-edges.tsv") == rows(plot / "mtr-edges.tsv")
with (root / "analyses/Uboth.fa").open() as f:
    tips = [line[1:].strip().split()[0] for line in f if line.startswith(">")]
expected = {r["tree"] for r in rows(plot / "panel-A-tips.tsv")}
assert len(tips) == 22 and set(tips) == expected | {"outgroup_GCA963719035"}, (
    set(tips) ^ expected
)
print(
    "Verified 21 genomes, 22 clock tips, 2,079 gene cluster counts and Mtr adjacencies."
)
