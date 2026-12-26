"""Name the error metric of Tables S23 and S24 in sup_table_8.xlsx.

The archived workbook labels both as MAE. The abundance errors (S23) are
median absolute errors (Metrics::mdae) and the damage errors (S24) are mean
absolute errors (Metrics::mae), as in scripts/extra/simulations.R.
"""
import sys
import openpyxl

path = sys.argv[1]
book = openpyxl.load_workbook(path)
names = {"S23": "Median absolute error", "S24": "Mean absolute error"}
for sheet in book.worksheets:
    label = names.get(sheet.title[:3])
    if label is None:
        continue
    header = next(r for r in range(1, 10) if sheet.cell(r, 4).value == "Metric")
    cells = [sheet.cell(r, 4) for r in range(header + 1, sheet.max_row + 1) if sheet.cell(r, 4).value is not None]
    assert cells and all(c.value in ("MAE", label) for c in cells), sheet.title
    for c in cells:
        c.value = label
    print(sheet.title, len(cells), label)
book.save(path)
