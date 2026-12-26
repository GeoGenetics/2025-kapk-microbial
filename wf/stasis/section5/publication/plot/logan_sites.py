"""Make the Fig. 7B Logan site list from Supplementary Table 32.

Usage: python3 logan_sites.py sup_table_32.xlsx logan-sites.tsv
Takes the runs marked "Shown in Fig. 7B", groups them by position rounded to
0.1 degrees, and writes the mean coordinates, run and sample counts per site.
"""
import sys, collections
import openpyxl

src, out = sys.argv[1:3]
ws = openpyxl.load_workbook(src, read_only=True).active
rows = list(ws.iter_rows(values_only=True))
head = rows[2]
col = {h: i for i, h in enumerate(head)}
# The column was renamed on 23 Dec; both names hold the same fraction.
frac = next(i for i, h in enumerate(head) if h and h.startswith('Fraction of'))
shown = [r for r in rows[3:] if r[col['Run']] and r[col['Shown in Fig. 7B']] == 'Yes']
site = collections.defaultdict(list)
for r in shown:
    lat, lon = float(r[col['Latitude']]), float(r[col['Longitude']])
    site[(round(lat, 1), round(lon, 1))].append(r)
with open(out, 'w') as o:
    o.write('lat\tlon\truns\tsamples\tmax_fraction_bin32\tcountry\trun_accessions\n')
    for k in sorted(site, key=lambda k: (-k[0], k[1])):
        g = site[k]
        lat = sum(float(r[col['Latitude']]) for r in g) / len(g)
        lon = sum(float(r[col['Longitude']]) for r in g) / len(g)
        o.write('\t'.join([f'{lat:.4f}', f'{lon:.4f}', str(len(g)),
                           str(len({r[col['BioSample']] for r in g})),
                           f"{max(r[frac] for r in g):.3f}",
                           g[0][col['Location']],
                           ','.join(r[col['Run']] for r in g)]) + '\n')
print('runs', len(shown), 'samples', len({r[col['BioSample']] for r in shown}), 'sites', len(site))
