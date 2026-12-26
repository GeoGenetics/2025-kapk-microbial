"""Follow up the A09 discrepancy on four-way complete sites, using every other tip."""

import csv, hashlib, sys
from pathlib import Path
from Bio import SeqIO
import numpy as np

inputs, run, dna, dest = map(Path, sys.argv[1:])
assert hashlib.sha256(dna.read_bytes()).hexdigest() == next(
    l.split()[0]
    for l in (Path(__file__).resolve().parents[2] / "dating/inputs.sha256")
    .read_text()
    .splitlines()
    if l.endswith("  Uboth.fa")
)
panel = list(csv.DictReader((inputs / "panel.tsv").open(), delimiter="\t"))
ids = {r["accession"]: r["tip"] for r in panel if r["source"] == "current"}
ids.update({"original": "bin_32", "long_unmerged": "bin_93"})
tips = set(ids.values())
assert len(tips) == 22
with (dest / "A09-quartets.tsv").open("w") as w:
    print(
        "alignment",
        "fourth_tip",
        "complete",
        "A09_A06",
        "A09_A10",
        "A06_A10",
        sep="\t",
        file=w,
    )
    for name, file, alpha in [
        ("protein", run / "trimmed.faa", b"ACDEFGHIKLMNPQRSTVWY"),
        ("nucleotide", dna, b"ACGT"),
    ]:
        records = {
            ids[r.id] if name == "nucleotide" else r.id: np.frombuffer(
                bytes(r.seq.upper()), dtype=np.uint8
            )
            for r in SeqIO.parse(file, "fasta")
        }
        assert tips <= records.keys()
        ok = {
            k: np.isin(records[k], np.frombuffer(alpha, dtype=np.uint8)) for k in tips
        }
        for tip in sorted(tips - {"A09", "A06", "A10"}):
            parts = ["A09", "A06", "A10", tip]
            keep = np.logical_and.reduce([ok[k] for k in parts])
            a, b, c, d = [records[k][keep] for k in parts]
            counts = (
                (a == b) & (c == d) & (a != c),
                (a == c) & (b == d) & (a != b),
                (b == c) & (a == d) & (a != b),
            )
            print(
                name,
                tip,
                len(a),
                *(int(mask.sum()) for mask in counts),
                sep="\t",
                file=w,
            )
