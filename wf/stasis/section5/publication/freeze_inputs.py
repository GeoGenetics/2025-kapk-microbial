"""Create private, minimal inputs for supplement.sh without exporting a manuscript or comments."""

import json, shutil, hashlib, sys
from pathlib import Path
from inline import read

src = Path(sys.argv[1]).resolve()
dst = Path(sys.argv[2]).resolve()
dst.mkdir(parents=True)
si = Path("inputs/si-export-20261219/si.json")
tables, captions = read(src / si)


def paragraph(text):
    return {"paragraph": {"elements": [{"textRun": {"content": text}}]}}


content = []
for k, blocks in tables.items():
    content.append(paragraph("Table " + k + " | " + captions[k]))
    for block in blocks:
        rows = [
            {"tableCells": [{"content": [paragraph(v)]} for v in row]} for row in block
        ]
        content.append({"table": {"tableRows": rows, "columns": len(block[0])}})
(dst / si).parent.mkdir(parents=True)
(dst / si).write_text(
    json.dumps(
        {"tabs": [{"documentTab": {"body": {"content": content}}}]}, ensure_ascii=False
    )
)
assert read(dst / si) == (tables, captions)
files = [
    f"inputs/supplementary-tables-20261219/sup_table_{i}.xlsx" for i in range(1, 9)
]
files.extend(
    f"previous-nature-submission/supplementary/figures/supp-fig-{i}.pdf"
    for i in range(1, 10)
)
files.extend(
    "outputs/Section5-20261218/" + name
    for name in [
        "Section5-full-tree.pdf",
        "hyphy/editorial/Mtr-gene-order.pdf",
        "functional-bridge/Toolik.pdf",
        "gene-contig-damage/Contig-damage.xlsx",
        "figure7-mch/ring-v14/Protein-atlas.zip",
        "figure7-mch/ring-v14/Protein-atlas.xlsx",
        "figure7-mch/ring-v14/Sites-220.pdf",
    ]
)
for f in files:
    (dst / f).parent.mkdir(exist_ok=True, parents=True)
    source = Path(sys.argv[3]) / "Mtr-gene-order.pdf" if f.endswith("Mtr-gene-order.pdf") else src / f
    shutil.copyfile(source, dst / f)
with (dst / "SHA256SUMS").open("w") as stream:
    for f in [si, *files]:
        print(
            hashlib.sha256((dst / f).read_bytes()).hexdigest(), f, sep="  ", file=stream
        )
