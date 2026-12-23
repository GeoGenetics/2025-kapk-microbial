"""Compare two tab-separated tables cell by cell.

Text cells must match exactly. Numeric cells may differ by at most
1e-12 of their size. Built on an Apple Silicon Mac, Tree-identity.tsv
differed from the Linux build in the 15th significant digit of five
values (at most 1e-15 of their size). Any other difference fails.
"""
import math
import sys


def number(text):
    try:
        value = float(text)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


expected, found = (open(p).read().splitlines() for p in sys.argv[1:3])
if len(expected) != len(found):
    sys.exit(f"{sys.argv[2]}: {len(found)} lines, expected {len(expected)}")
largest = 0.0
for line, (a, b) in enumerate(zip(expected, found), 1):
    a, b = a.split("\t"), b.split("\t")
    if len(a) != len(b):
        sys.exit(f"{sys.argv[2]}:{line}: {len(b)} columns, expected {len(a)}")
    for x, y in zip(a, b):
        if x == y:
            continue
        u, v = number(x), number(y)
        if u is None or v is None:
            sys.exit(f"{sys.argv[2]}:{line}: {y!r}, expected {x!r}")
        gap = abs(u - v) / max(1.0, abs(u))
        if gap > 1e-12:
            sys.exit(f"{sys.argv[2]}:{line}: {y}, expected {x}")
        largest = max(largest, gap)
if largest:
    print(f"{sys.argv[2]}: numbers agree to within {largest:.1e} of their size")
