"""Independent approximate ML placement check on the full tree and two exclusions."""

import csv, subprocess, re, sys
from pathlib import Path
from Bio import SeqIO, Phylo
from concurrent.futures import ThreadPoolExecutor

path = Path(sys.argv[1]).resolve()
aln = {r.id: r for r in SeqIO.parse(path / "trimmed.faa", "fasta")}
cov = list(csv.DictReader(open(path / "coverage.tsv"), delimiter="\t"))
failed = set(
    re.findall(
        r"^\s*\d+\s+(\S+)\s+[\d.]+%\s+failed\s+", (path / "broad.log").read_text(), re.M
    )
)
sparse = {r["tip"] for r in cov if float(r["fraction"]) < 0.50}
assert set(aln) == {r["tip"] for r in cov} and len(failed) == 14 and len(sparse) == 2
sets = {"all": set(), "coverage": sparse, "composition": sparse | failed}


def run(item):
    key, drop = item
    sub = path / "checks" / key
    sub.mkdir(parents=True, exist_ok=True)
    SeqIO.write([v for k, v in aln.items() if k not in drop], sub / "input.fa", "fasta")
    (sub / "removed.txt").write_text("".join(f"{v}\n" for v in sorted(drop)))
    with open(sub / "tree.nwk", "w") as f, open(sub / "log", "w") as log:
        subprocess.run(
            ["FastTree", "-lg", "-gamma", "-seed", "1719", "input.fa"],
            cwd=sub,
            stdout=f,
            stderr=log,
            check=True,
        )
    tree = Phylo.read(sub / "tree.nwk", "newick")
    assert set(t.name for t in tree.get_terminals()) == set(aln) - drop
    return key, len(tree.get_terminals())


with ThreadPoolExecutor(3) as pool:
    for res in pool.map(run, sets.items()):
        print(*res, flush=True)
