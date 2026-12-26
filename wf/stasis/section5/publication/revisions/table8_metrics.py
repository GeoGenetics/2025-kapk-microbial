"""Revise Tables S22-S24 in the archived sup_table_8.xlsx.

S22: recall counted per run. The archived table counted a species as missed
only when no run found it, and left out runs without false positives. The
statistics are recomputed from analysis/source-data/synthetic-detection.tsv,
as in scripts/12--summary-tables.R.

S23 and S24: the archived workbook labels both metrics MAE. The abundance
errors (S23) are median absolute errors (Metrics::mdae) and the damage errors
(S24) mean absolute errors (Metrics::mae), as in scripts/extra/simulations.R.

Usage: table8_metrics.py WORKBOOK SYNTHETIC_DETECTION_TSV
"""
import csv
import statistics as st
import sys
from collections import defaultdict

import openpyxl

path, detection = sys.argv[1:3]
book = openpyxl.load_workbook(path)

runs = defaultdict(list)
for r in csv.DictReader(open(detection), delimiter="\t"):
    p, rc = float(r["precision"]), float(r["recall"])
    values = {"precision": p, "recall": rc,
              "F1": 2 * p * rc / (p + rc), "F05": 1.25 * p * rc / (0.25 * p + rc)}
    for metric, v in values.items():
        runs[("k" + r["k"], int(r["ani"]), float(r["breadth_min"]), metric)].append(v)

names = {"S23": "Median absolute error", "S24": "Mean absolute error"}
for sheet in book.worksheets:
    tag = sheet.title[:3]
    if tag != "S22" and tag not in names:
        continue
    header = next(r for r in range(1, 10) if sheet.cell(r, 4).value == "Metric")
    rows = [r for r in range(header + 1, sheet.max_row + 1) if sheet.cell(r, 4).value is not None]
    if tag == "S22":
        assert len(rows) == len(runs) == 600
        for r in rows:
            v = runs[(sheet.cell(r, 1).value, int(sheet.cell(r, 2).value), float(sheet.cell(r, 3).value), sheet.cell(r, 4).value)]
            for col, x in zip(range(5, 9), (st.mean(v), st.stdev(v), len(v), st.median(v))):
                sheet.cell(r, col).value = x
        print(sheet.title, len(rows), "per-run statistics")
    elif tag in names:
        cells = [sheet.cell(r, 4) for r in rows]
        assert cells and all(c.value in ("MAE", names[tag]) for c in cells), sheet.title
        for c in cells:
            c.value = names[tag]
        print(sheet.title, len(cells), names[tag])
book.save(path)
