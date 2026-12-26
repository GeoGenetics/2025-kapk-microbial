"""Refresh the native-bin quality fields while retaining the expanded sensitivity."""

import csv
from pathlib import Path
import sys
from catalogue import table


def refresh(path, dest):
    quality = table(Path(__file__).with_name("catalogue.tsv"), "Name")
    rows = table(path, "tip")
    if len(rows) != 21 or rows["bin_93"]["qc_source"] != "bin_93_expanded":
        raise ValueError(f"Unexpected tree panel in {path}")
    for tip, group in [("bin_32", "119_50"), ("bin_93", "long_unmerged")]:
        r = rows[tip]
        q = quality[group + "__" + tip]
        for field in ("completeness", "contamination"):
            value = format(float(q[field]), ".12g")
            r["tree_assembly_" + field] = value
            if r["qc_source"] == tip:
                r[field] = value
    with dest.open("w") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=next(iter(rows.values())),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows.values())


if __name__ == "__main__":
    refresh(Path(sys.argv[1]), Path(sys.argv[2]))
