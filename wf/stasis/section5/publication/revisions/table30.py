"""Add the probability of a slower bin_32 rate to Table 30.

Usage: python3 table30.py Rate-probability.tsv tables/sup_tables_27-30.xlsx
The probabilities come from dating/replay.py, which reads the same 64 BEAST2
chains as the clock estimates and discards the first 20% of each chain.
The workbook is changed in place.
"""
import csv, sys
from copy import copy
import openpyxl

rates, book = sys.argv[1:3]
p = {r['design']: r for r in csv.DictReader(open(rates), delimiter='\t')}
assert sorted(p) == ['F27', 'F54', 'OL']
wb = openpyxl.load_workbook(book)
ws = wb['S30 - Molecular clock']
old = 'The two probabilities refer to a younger bin_93.'
t = ws['A2'].value
assert t.count(old) == 1
ws['A2'] = t.replace(old, 'In the upper section, the probabilities refer to a younger bin_93; '
                          'in the lower section, they refer to a lower substitution rate for bin_32 '
                          'than for the background.')
for m in ('A1:F1', 'A2:F2', 'A11:F11'):
    ws.unmerge_cells(m)
    ws.merge_cells(m.replace('F', 'H'))
assert [ws.cell(r, 1).value for r in range(12, 17)] == ['Model', 'OL', 'L', 'F27', 'F54']
values = {12: ('Prior probability of a lower bin_32 rate', 'Posterior probability of a lower bin_32 rate'),
          14: ('fixed ratio', 'fixed ratio')}
for row, tag in ((13, 'OL'), (15, 'F27'), (16, 'F54')):
    values[row] = (float(p[tag]['P_slower_prior']), float(p[tag]['P_slower_posterior']))
for r in (1, 2, 11, 12, 13, 14, 15, 16):
    for c in (7, 8):
        x, s = ws.cell(r, c), ws.cell(r, 6)
        for a in ('font', 'fill', 'border', 'alignment'):
            setattr(x, a, copy(getattr(s, a)))
        if r in values:
            x.value = values[r][c - 7]
            x.number_format = ws['F6'].number_format if r > 12 else 'General'
for c in 'GH':
    ws.column_dimensions[c].width = 25
ws.row_dimensions[12].height = 40
wb.save(book)
print('S30', {k: (v['P_slower_prior'], v['P_slower_posterior']) for k, v in p.items()})
