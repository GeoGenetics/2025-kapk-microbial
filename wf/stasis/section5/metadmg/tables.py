"""Write Supplementary Table 26 from checked TSVs, retaining the original S19 catalogue separately."""

import sys
from pathlib import Path
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.utils.dataframe import dataframe_to_rows
from zipfile import ZipFile, ZIP_DEFLATED

root = Path(sys.argv[1])
wb = Workbook()
wb.remove(wb.active)


def data(name):
    return pd.read_csv(
        root / (name + ".tsv"), sep="\t", dtype={"library": str}, keep_default_na=False
    )


def sheet(key, title, description, frame):
    sh = wb.create_sheet(key)
    end = get_column_letter(len(frame.columns))
    for ix, text in enumerate([title, description], 1):
        sh.merge_cells(f"A{ix}:{end}{ix}")
        c = sh.cell(ix, 1, text)
        c.font = Font(
            name="Calibri", size=13 if ix == 1 else 11, bold=ix == 1, color="19394B"
        )
        c.alignment = Alignment(wrap_text=True, vertical="center")
        sh.row_dimensions[ix].height = 27 if ix == 1 else 66
    for row in dataframe_to_rows(frame, index=False, header=True):
        sh.append(row)
    for c in sh[3]:
        c.font = Font(bold=True, color="FFFFFF")
        c.fill = PatternFill("solid", fgColor="285769")
        sh.column_dimensions[c.column_letter].width = max(
            16,
            len(c.value) + 4,
            {
                "sha256": 68,
                "genes": 54,
                "source": 29,
                "genome": 29,
                "region": 24,
                "interpretation": 34,
                "tip": 21,
            }.get(c.value, 0),
        )
    sh.row_dimensions[3].height = 23
    sh.freeze_panes = "C4"
    sh.auto_filter.ref = f"A3:{end}{sh.max_row}"
    sh.sheet_view.showGridLines = False
    for row in sh.iter_rows(min_row=4):
        for c in row:
            if isinstance(c.value, float) and not c.value.is_integer():
                c.number_format = "0.0000"
            if c.row % 2 == 0:
                c.fill = PatternFill("solid", fgColor="EFF5F6")
    sh.print_title_rows = "1:3"
    sh.page_setup.orientation = "landscape"
    sh.sheet_properties.pageSetUpPr.fitToPage = True
    sh.page_setup.fitToWidth = 1
    sh.page_setup.fitToHeight = 0


g = data("Genomes")
sheet(
    "26a Genomes",
    "Supplementary Table 26 | Genomes and DNA damage in Figure 7",
    "The 21 ingroup sequences include 19 modern genomes and two Kap København MAGs. OUT was used for rooting. The last row gives extended bin_93 quality only. Lengths are in bp, unmasked counts A/C/G/T, and CheckM2 estimates are percentages. Blank cells indicate unavailable values. The earlier 80 community bins are in Supplementary Table 19. Bin identifiers are specific to each analysis.",
    g,
)
a = data("AMBER-counts")
for label in ["first", "inner"]:
    a[label + "_fraction"] = a[label + "_both_events"] / a[label + "_both_eligible"]
sheet(
    "26b Observations",
    "AMBER | Observed terminal substitutions",
    "First denotes the outermost base and inner pools positions 11–15. Events are C→T at 5′ and G→A at 3′. Eligible counts refer to reference bases inferred from independent interior evidence. Pool sums S13, S16 and S17 across the native bin_93. Each fraction is the sum of events divided by the sum of eligible counts.",
    a,
)
sheet(
    "26c Library models",
    "AMBER | Library-specific damage models",
    "AMBER estimates a separate amplitude and decay constant (lambda) for each end using alignment evidence against the input assembly. Limits are nominal amplitude ± 1.96 SE. Classification is the program output for each library. The three long libraries share a genotype and retain separate damage curves. These model parameters differ from the observed fractions in 26b.",
    data("AMBER-models"),
)
sheet(
    "26d Profiles",
    "AMBER | Observed profiles",
    "Ranks 1–25 count inward from the physical ends. The reference comes from interior observations. S13, S16 and S17 are the components of pool. Do not add the pooled counts to the individual libraries.",
    data("AMBER-profiles"),
)
c = data("AMBER-contigs")
sheet(
    "26e Contigs",
    "AMBER | First position by contig and library",
    "Assembly-reference counts at the outer ends underlying the library profiles in 26c. They use a different reference from 26b. CT and GA denote 5′ C→T and 3′ G→A. Zero opportunities give no estimate. S17 lacks k119_227342 in its BAM header, shown as blank.",
    c,
)
for scope, key in [
    ("global", "26f MAG sensitivity"),
    ("local", "26g Contig sensitivity"),
]:
    d = data("metaDMG-" + scope)
    d["interpretation"] = [
        "Internal ends included"
        if g == "bin_93" and e == "both"
        else "5′ only"
        if e == "outer"
        else "Merged reference"
        for g, e in zip(d.genome, d.ends)
    ]
    d["above_threshold"] = d["above_threshold"].astype(object)
    d.loc[d.interpretation == "Internal ends included", "above_threshold"] = None
    sheet(
        key,
        "metaDMG | "
        + ("Genome" if scope == "global" else "Contig")
        + " sensitivity analysis",
        "Bayesian fit over 35 positions. Records are primary alignments. Both uses both read ends. Outer uses each read’s 5′ end, including both mates for bin_93. The two-ended bin_93 diagnostic includes internal ends and is excluded from threshold calls. Criteria are Dmax ≥ 0.11, significance > 2 and ≥ 134 reads. Significance is Dmax / damage_std. A_std is posterior amplitude SD. Genes identify focal contigs.",
        d,
    )
path = root / "sup_table_26.xlsx"
wb.save(path)
check = load_workbook(path, read_only=True)
assert [s.max_row - 3 for s in check] == [23, 5, 4, 250, 1848, 4, 1359]
assert [s.title for s in check] == wb.sheetnames
for original, copy in zip(wb, check):
    for a, b in zip(original.values, copy.values, strict=True):
        for x, y in zip(a, b, strict=True):
            if isinstance(x, float):
                assert abs(x - y) < 1e-10
            else:
                assert (None if x == "" else x) == y
check.close()
with ZipFile(root / "Table-26-data.zip", "w", ZIP_DEFLATED) as z:
    for f in sorted(root.glob("*.tsv")):
        z.write(f, f.name)
print(path, path.stat().st_size)
