"""Stream complete records for exactly one marker from wrapped FASTA files."""

import argparse
from pathlib import Path
import sys


def collect(marker, paths, output):
    seen = set()
    for path in paths:
        active = False
        with path.open() as handle:
            for line in handle:
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    active = name.endswith("_" + marker)
                    if active:
                        if name in seen:
                            raise ValueError(f"duplicate marker record {name}")
                        seen.add(name)
                if active:
                    print(line.rstrip(), file=output)
    if not seen:
        raise ValueError(f"no records for marker {marker}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("marker")
    parser.add_argument("fasta", type=Path, nargs="+")
    args = parser.parse_args()
    collect(args.marker, args.fasta, sys.stdout)
