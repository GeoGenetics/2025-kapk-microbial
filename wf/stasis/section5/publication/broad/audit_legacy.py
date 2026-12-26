"""Count historical records truncated to one FASTA line. Preserve duplicate multiplicity."""

import sys
from pathlib import Path
from collections import Counter
from Bio import SeqIO

p = Path(sys.argv[1])
markers = [
    l.split()[1]
    for l in (p / "07_concatenated/partitions.txt").read_text().splitlines()
    if l.strip()
]
pred = sorted((p / "04_extracted").glob("*_markers.faa"))
records = [r for f in pred for r in SeqIO.parse(f, "fasta")]
print(
    "marker",
    "aligned",
    "duplicate_ids",
    "first_line_only",
    "longer_source_without_stop",
    "max_old",
    "max_source",
    sep="\t",
)
for m in markers:
    expected = [(r.id, str(r.seq).upper()) for r in records if r.id.endswith("_" + m)]
    old = [
        (r.id, str(r.seq).upper().replace("-", ""))
        for r in SeqIO.parse(p / "05_aligned" / (m + ".aln.faa"), "fasta")
    ]
    assert Counter(old) == Counter((k, v[:60].rstrip("*")) for k, v in expected)
    longer = sum(len(s.rstrip("*")) > 60 for k, s in expected)
    print(
        m,
        len(old),
        len(old) - len(dict(old)),
        len(old),
        longer,
        max(len(v) for k, v in old),
        max(len(v.rstrip("*")) for k, v in expected),
        sep="\t",
    )
