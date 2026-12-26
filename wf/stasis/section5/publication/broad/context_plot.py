"""Draw the marker phylogeny. Report support by unrooted split before rooting for display."""

import csv, argparse
from pathlib import Path
from Bio import Phylo, SeqIO
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("run", type=Path)
ap.add_argument("panel", type=Path)
ap.add_argument("output", type=Path)
ap.add_argument(
    "--biomes", type=Path, help="Audited habitat table for the bin_32-only analysis"
)
ap.add_argument(
    "--screen",
    action="store_true",
    help="Use FastTree support in the preliminary proof",
)
args = ap.parse_args()
d = args.run
o = args.output
o.mkdir(exist_ok=True, parents=True)


def read(f):
    return list(csv.DictReader(open(f), delimiter="\t"))


cov = {r["tip"]: r for r in read(d / "coverage.tsv")}
names = {r["tip"]: r for r in read(args.panel)}
with_habitat = args.biomes is not None
assert set(names) == set(cov) and len(names) == (92 if with_habitat else 93)
if with_habitat:
    rows = read(args.biomes)
    metadata = {r["tip"]: r for r in rows}
    assert (
        len(rows) == len(names)
        and set(metadata) == set(names)
        and "bin_93" not in names
    )
    for tip, r in metadata.items():
        assert r["accession"] == names[tip]["accession"].removeprefix("outgroup_")
    habitat_colours = {
        colour: habitats
        for colour, habitats in [
            (
                "#437397",
                ["Active layer", "Permafrost", "Permafrost soil", "Tundra soil"],
            ),
            (
                "#1F766B",
                ["Peat", "Peatland", "Wetland soil", "Bog", "Wet sedge", "Floodplain"],
            ),
            ("#7C6196", ["Freshwater", "Marine sediment", "Groundwater"]),
            ("#846435", ["Rice field", "Soil", "Bioreactor"]),
            ("#687179", ["Sediment", "Core sediment"]),
            ("#A53429", ["Ancient sediment"]),
        ]
    }
    hues = {s: c for c, groups in habitat_colours.items() for s in groups}
    qualifiers = {"Incubation": "*", "Mesocosm": "†", "Unassigned": "‡", "": ""}
current = {x for x, v in names.items() if v["source"] == "current"}
focal = current - {"OUT"}
outgroup = frozenset(
    "GCA000011005 GCA000063445 GCA002067315 GCA035506375 GCF000251105 GCF021023085".split()
)


def leaves(n):
    return frozenset(t.name for t in n.get_terminals())


def key(s, univ):
    return min([s, univ - s], key=lambda g: (len(g), sorted(g)))


def split_table(t):
    taxa = leaves(t)
    parts = {}
    for n in t.get_nonterminals():
        if n is t.root:
            continue
        side = key(leaves(n), taxa)
        if n.confidence is not None:
            value = (float(n.confidence),)
        elif n.name:
            value = tuple(float(s) for s in n.name.split("/"))
        else:
            value = ()
        parts[side] = value
    return parts


def newick(p):
    t = Phylo.read(p, "newick")
    assert len(t.get_terminals()) == len(leaves(t))
    return t


def support(v):
    return "/".join(f"{x:g}" for x in v) if v else "NA"


def summarize(k, t):
    taxa = leaves(t)
    parts = split_table(t)
    for name, g in [
        ("focal", focal),
        ("focal_plus_GCA963719035", current),
        ("external_root", outgroup),
    ]:
        group = g & taxa
        if not group:
            continue
        sides = [s for p in parts for s in (p, taxa - p) if s >= group]
        if not sides:
            continue
        small = min(sides, key=len)
        yield [
            k,
            len(taxa),
            name,
            len(group),
            len(small),
            ",".join(sorted(small - group)),
            support(parts[key(small, taxa)]),
        ]


all_trees = {
    k: newick(d / "checks" / k / "tree.nwk") for k in ["all", "coverage", "composition"]
}
if not args.screen:
    assert "Total wall-clock time used" in (d / "broad.iqtree").read_text()
    all_trees["IQ-TREE"] = newick(d / "broad.treefile")
with open(o / "Support.tsv", "w") as stream:
    print(
        "analysis",
        "tips",
        "split",
        "expected",
        "observed",
        "additional",
        "support",
        file=stream,
        sep="\t",
    )
    for k, t in all_trees.items():
        for row in summarize(k, t):
            print(*row, file=stream, sep="\t")
tree = all_trees["all" if args.screen else "IQ-TREE"]
univ = leaves(tree)
assert univ == set(cov)
bip = split_table(tree)
assert len(bip) == len(cov) - 3
if args.screen:
    # FastTree assigns no support to reinstated copies of identical sequences.
    sequences = {r.id: str(r.seq) for r in SeqIO.parse(d / "trimmed.faa", "fasta")}
    for group, value in bip.items():
        if not value:
            assert len(group) > 1 and len({sequences[t] for t in group}) == 1
        else:
            assert len(value) == 1
else:
    assert all(len(x) == 2 for x in bip.values())
root_edge = next(n for n in tree.get_nonterminals() if key(leaves(n), univ) == outgroup)
old = tree.distance("bin_32", "GCA000011005")
tree.root_with_outgroup(root_edge, outgroup_branch_length=root_edge.branch_length / 2)
assert abs(old - tree.distance("bin_32", "GCA000011005")) < 1e-8
assert {leaves(n) for n in tree.root.clades} == {outgroup, univ - outgroup}


def order(n):
    n.clades.sort(
        key=lambda c: (len(leaves(c) & focal) > 0, -len(leaves(c)), sorted(leaves(c)))
    )
    for child in n.clades:
        order(child)


order(tree.root)
x = tree.depths()
mx = max(x.values())
y = {n: i for i, n in enumerate(tree.get_terminals())}
for n in tree.get_nonterminals(order="postorder"):
    y[n] = np.mean([y[c] for c in n.clades])
plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.family": "DejaVu Sans",
        "font.size": 6,
        "axes.linewidth": 0.5,
    }
)
fig = plt.figure(figsize=(180 / 25.4, 258 / 25.4))
ax = fig.add_axes([0.026, 0.018, 0.96, 0.966])
ax.set_xlim(-0.03, 2.40 if with_habitat else 1.90)
ax.set_ylim(-5, 96)
ax.axis("off")
ink = "#26323B"
muted = "#66747B"
red = "#A53429"
blue = "#225D85"


def colour(tag):
    return (
        red
        if tag.startswith("bin_")
        else ("#79538A" if tag == "OUT" else blue if tag in focal else ink)
    )


def line(a, b, c=ink, w=0.45, **kwargs):
    ax.plot(a, b, color=c, lw=w, solid_capstyle="butt", **kwargs)


def strong(v):
    return v[0] >= 0.95 if args.screen else (v[0] >= 80 and v[1] >= 95)


for n in tree.get_nonterminals(order="preorder"):
    kids = n.clades
    line([x[n] / mx] * 2, [y[kids[0]], y[kids[-1]]])
    for c in kids:
        line([x[n] / mx, x[c] / mx], [y[c], y[c]])
for n in tree.get_nonterminals():
    if n is tree.root:
        continue
    v = bip.get(key(leaves(n), univ))
    if v and strong(v):
        ax.plot(x[n] / mx, y[n], "o", ms=2.15, mec="white", mew=0.15, mfc=ink)
for n in tree.get_terminals():
    tag = n.name
    h = y[n]
    co = colour(tag)
    line([x[n] / mx + 0.004, 1.015], [h, h], "#BAC1C5", 0.25, ls=(0, (2, 2)))
    if tag in current:
        ax.plot(
            1.026,
            h,
            "s" if tag.startswith("bin_") else "o",
            ms=2.95,
            mec="none",
            mfc=co,
        )
    label = tag
    if tag == "OUT":
        label = "GCA963719035"
    elif tag == "bin_32":
        label = "bin_32   119_50"
    elif tag == "bin_93":
        label = "bin_93   Long unmerged"
    elif tag in focal:
        label = tag + "   " + names[tag]["accession"]
    ax.text(
        1.044,
        h,
        label,
        color=co,
        va="center",
        fontsize=5.45,
        fontweight="bold" if tag.startswith("bin_") else "normal",
    )
    shift = 0.50 if with_habitat else 0
    if with_habitat:
        rec = metadata[tag]
        habitat = rec["habitat"]
        ax.add_patch(
            Rectangle((1.603, h - 0.33), 0.012, 0.66, color=hues[habitat], lw=0)
        )
        ax.text(
            1.637,
            h,
            habitat + qualifiers[rec["treatment"]],
            va="center",
            fontsize=5.3,
            color=ink,
        )
    fraction = float(cov[tag]["fraction"])
    for w, col in [(1, "#E6E9EA"), (fraction, co if tag in current else "#89969B")]:
        ax.add_patch(
            Rectangle((1.603 + shift, h - 0.206), 0.158 * w, 0.412, color=col, lw=0)
        )
    ax.text(
        1.887 + shift,
        h,
        f"{fraction * 100:.1f}",
        va="center",
        ha="right",
        color=co,
        fontsize=5.2,
    )
ax.text(1.044, 94, "Genome", weight="bold", color=ink)
if with_habitat:
    ax.text(1.603, 94, "Source habitat", weight="bold", color=ink)
    ax.text(
        0.02,
        -0.98,
        "* Incubation      † Mesocosm      ‡ Treatment unknown",
        fontsize=5.2,
        color=ink,
    )
ax.text(1.887 + shift, 94, "Called sites (%)", ha="right", weight="bold", color=ink)
scale = next(s for s in [0.1, 0.05, 0.02, 0.01, 0.005] if s < mx * 0.25)
line([0.02, 0.02 + scale / mx], [-2.25, -2.25], w=0.8)
ax.text(0.02, -3.95, f"{scale:g} substitutions per amino acid site", color=ink)
legend = [
    ("Kap København", red, "s"),
    ("Modern focal panel", blue, "o"),
    ("Focal outgroup", "#79538A", "o"),
    ("Local support ≥0.95" if args.screen else "SH-aLRT ≥80 and UFBoot ≥95", ink, "o"),
]
for pos, (lab, col, mark) in zip(
    [0.76, 1.13, 1.55, 1.96] if with_habitat else [0.605, 0.923, 1.263, 1.569], legend
):
    ax.plot(pos, -2.55, mark, ms=3, mfc=col, mec="none")
    ax.text(pos + 0.017, -2.55, lab, va="center", fontsize=5.1, color=ink)
if args.screen:
    ax.text(0.02, 94, "FastTree   |   preliminary", fontsize=6, color=muted)
fig.canvas.draw()
renderer = fig.canvas.get_renderer()
for text in ax.texts:
    bounds = text.get_window_extent(renderer)
    assert bounds.x0 >= 0 and bounds.x1 <= fig.bbox.width + 1, text.get_text()
    if text.get_position()[0] == 1.044:
        assert bounds.x1 < ax.transData.transform((1.596, 0))[0], text.get_text()
    if text.get_position()[0] == 1.637:
        assert bounds.x1 < ax.transData.transform((2.096, 0))[0], text.get_text()
for ext in ("pdf", "png"):
    fig.savefig(o / ("Marker-tree." + ext), dpi=600)
fig.savefig(o / "Preview.png", dpi=155)
