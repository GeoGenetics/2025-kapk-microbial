"""Cross-check source and published workbooks, independent of the display renderer."""

import math
import json
import os
import sys
import tempfile
from collections import Counter
from pathlib import Path

from extract import extract


def read(path, first, key):
    with path.open() as stream:
        for line in stream:
            n, values = json.loads(line)
            if n < first:
                continue
            # The S4 publication copy spells out missing mapping quality.
            if key == "S04" and values[10] == "NA":
                values[10] = ""
            yield tuple(values)


def s4_roundoff(observed, expected):
    # Both Excel writers export 15 significant digits. Allow one unit of
    # their final decimal place, plus binary conversion roundoff. Identifiers,
    # missing cells, counts and taxonomic labels still have to agree exactly.
    continuous = {
        5,
        6,
        7,
        8,
        9,
        11,
        12,
        13,
        16,
        17,
        18,
        19,
        20,
        22,
        23,
        24,
        25,
        26,
        27,
        33,
        34,
    }

    def sort_key(row):
        return tuple(v for i, v in enumerate(row) if i not in continuous) + tuple(
            float(row[i]) if row[i] else -math.inf for i in sorted(continuous)
        )

    max_rel = 0.0
    unmatched = 0
    for a, b in zip(
        sorted(observed.elements(), key=sort_key),
        sorted(expected.elements(), key=sort_key),
        strict=True,
    ):
        mismatch = False
        for i, (left, right) in enumerate(zip(a, b, strict=True)):
            if left == right:
                continue
            if i not in continuous or not left or not right:
                mismatch = True
                continue
            x, y = float(left), float(right)
            if not (math.isfinite(x) and math.isfinite(y)):
                mismatch = True
                continue
            scale = max(abs(x), abs(y))
            if scale:
                max_rel = max(max_rel, abs(x - y) / scale)
                unit = 10.0 ** (math.floor(math.log10(scale)) - 14)
                if abs(x - y) > unit + 2 * math.ulp(scale):
                    mismatch = True
        unmatched += mismatch
    return unmatched, max_rel


def compare(workbooks, published):
    failed = []
    with tempfile.TemporaryDirectory() as work:
        os.environ["cache"] = work
        folder = Path(work) / "rows"
        folder.mkdir()
        print(
            "table\trows\treference_rows\textra\tmissing\texact_row_differences\tmax_relative_delta"
        )
        counts = [7, 2, 2, 1, 4, 2, 1, 5]
        for book, sheets in enumerate(counts, 1):
            # S12 is a supplied set of curated definitions.
            if book == 4:
                continue
            name = f"sup_table_{book}.xlsx"
            for j in range(1, sheets + 1):
                key = f"S{sum(counts[:book-1]) + j:02d}"
                # Use Excel's 15 significant digits directly. Converting to the
                # eight-digit display first can send a rounding tie either way.
                for directory, tag in [(workbooks, key), (published, key + "-ref")]:
                    extract(directory / name, book, j, tag, report=False, precision=15)
                observed = Counter(read(folder / (key + ".jsonl"), 4 if key == "S19" else 2, key))
                expected = Counter(read(folder / (key + "-ref.jsonl"), 4, key))
                extra = (observed - expected).total()
                missing = (expected - observed).total()
                exact_diff = max(extra, missing)
                max_rel = 0.0
                if key == "S04" and extra == missing and extra:
                    extra, max_rel = s4_roundoff(
                        observed - expected, expected - observed
                    )
                    missing = extra
                print(
                    key,
                    observed.total(),
                    expected.total(),
                    extra,
                    missing,
                    exact_diff,
                    max_rel,
                    sep="\t",
                    flush=True,
                )
                if extra or missing or not expected:
                    failed.append(key)
    if failed:
        sys.exit("Workbook differences: " + ", ".join(failed))


if __name__ == "__main__":
    compare(Path(sys.argv[1]), Path(sys.argv[2]))
