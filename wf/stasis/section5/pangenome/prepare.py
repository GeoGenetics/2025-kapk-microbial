"""Normalise the verified 21 input assemblies without changing contig order."""

import csv
from hashlib import sha256
from pathlib import Path
from Bio import SeqIO
from sys import argv

root = Path(argv[1])
with open(Path(__file__).with_name("catalog.tsv")) as handle:
    panel = list(csv.DictReader(handle, delimiter="\t"))
if len(panel) != 21 or len({r["tip"] for r in panel}) != 21:
    raise ValueError("Expected the 21 distinct ingroup assemblies")
Path("inputs").mkdir()
for r in panel:
    tag = r["index"]
    source = root / "genomes" / (r["tip"] + ".fa")
    if sha256(source.read_bytes()).hexdigest() != r["file_sha256"]:
        raise ValueError(f"Unexpected FASTA digest for {source}")
    records = [(q.id, str(q.seq).upper()) for q in SeqIO.parse(source, "fasta")]
    if len(records) != len(dict(records)) or len(records) != int(r["contigs"]):
        raise ValueError(f"Unexpected contigs for {source}")
    with open(f"inputs/{tag}.fa", "w") as out:
        for index, (name, seq) in enumerate(records):
            if not set(seq) <= set("ACGTN"):
                raise ValueError(f"Invalid sequence {source} {name}")
            print(
                ">" + (name if tag in ("O", "U") else str(index)),
                seq,
                sep="\n",
                file=out,
            )
