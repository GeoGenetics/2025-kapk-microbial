import pandas as pd, numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D

plt.rcParams.update(
    {
        "font.size": 8,
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "text.color": "#252733",
        "axes.labelcolor": "#252733",
        "axes.edgecolor": "#52525a",
    }
)
t = pd.read_table("RNA/targets.tsv", names=["seq", "gene", "pos", "tips"])
t = t[t.tips.str.contains("bin_32")]
s = pd.read_table("RNA_summary.tsv").query('family=="Mtr"').reset_index(drop=True)
l = (
    pd.read_table("Mtr_ligands.tsv")
    .sort_values(["protein", "pos"])
    .reset_index(drop=True)
)
c = pd.read_table("RNA_sites.tsv").query("ligand").set_index(["run", "gene", "pos"])
a = pd.DataFrame(index=s.run)
for x in l.itertuples():
    available = (
        (t.gene == x.protein) & (t.pos <= 3 * x.pos - 2) & (t.pos >= 3 * x.pos - 50)
    ).any()
    a[x.site] = [
        c.loc[(r, x.protein, x.pos), "n_pairs"]
        if (r, x.protein, x.pos) in c.index
        else (0 if available else -1)
        for r in a.index
    ]
assert (a >= 0).sum(axis=1).eq(23).all()
assert (a > 0).sum(axis=1).tolist() == list(s.ligand51)
a.to_csv("RNA_contacts.tsv", sep="\t")
labels = [
    "Wet sedge   4 h   R1",
    "Wet sedge 24 h   R1",
    "Tussock       4 h   R2",
    "Tussock       4 h   R1",
    "Tussock     24 h   R3",
]
h = pd.read_table("RNA_hits.tsv")
h = h[h.gene.str.startswith("Mtr")]
b = (
    h.groupby(["run", "gene"])
    .sha256.nunique()
    .unstack()
    .reindex(list(s.run))
    .fillna(0)
    .astype(int)
)
b.to_csv("RNA_genes.tsv", sep="\t")
fig = plt.figure(figsize=(7.25, 4.35))
ax = fig.add_axes([0.21, 0.56, 0.365, 0.325])
ax2 = fig.add_axes([0.66, 0.56, 0.31, 0.325])
ax3 = fig.add_axes([0.21, 0.139, 0.76, 0.213])
for axx, lab, x, y in [
    (ax, "a", -0.51, 1.14),
    (ax2, "b", -0.14, 1.14),
    (ax3, "c", -0.245, 1.4),
]:
    axx.text(x, y, lab, transform=axx.transAxes, weight="bold", size=11)
for i, r in s.iterrows():
    v = 1e6 / r.total * np.array([r.min100_pairs, r.distinct_pairs])
    color = "#246b74" if i < 2 else "#824277"
    ax.plot(v, [i, i], "-", lw=1, c=color)
    for j, u in enumerate(v):
        ax.plot(u, i, "o", mec=color, mfc=color if j else "white", ms=5)
ax.set(
    xscale="log",
    xlim=(0.04, 65),
    ylim=(4.5, -0.5),
    yticks=range(5),
    yticklabels=labels,
    xticks=[0.1, 1, 10],
    xticklabels=["0.1", "1", "10"],
    xlabel="Distinct matching pairs per million spots",
)
ax.tick_params(axis="y", length=0, pad=6)
ax.spines[["left", "right", "top"]].set_visible(False)
ax.legend(
    [
        Line2D([], [], marker="o", ms=4, color="#414453", linestyle="", mfc=c)
        for c in ["#414453", "white"]
    ],
    ["≥51 bases", "≥100 bases"],
    frameon=False,
    ncol=2,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.99),
    handletextpad=0.1,
    columnspacing=1.1,
)
ax2.imshow(
    np.log1p(b.values),
    cmap=ListedColormap(
        ["#f0f3f5", "#d8e6e9", "#aeced4", "#80b3b9", "#4f929c", "#2e737e", "#18535e"]
    ),
    aspect="auto",
)
for (i, j), val in np.ndenumerate(b.values):
    if val:
        ax2.text(
            j,
            i,
            str(val),
            ha="center",
            va="center",
            size=7,
            color="white" if val > 48 else "#151930",
        )
ax2.set(xticks=range(8), xticklabels=list("ABCDEFGH"), yticks=[], xlabel="Mtr subunit")
ax2.set_title("Distinct pairs per subunit", fontsize=8, pad=6)
ax2.tick_params(length=0)
colors = ["#e1e2e5", "#fff", "#9a9dc9", "#534285"]
for i, row in enumerate(a.values):
    for j, val in enumerate(row):
        ix = 0 if val == -1 else 1 if val == 0 else 2 if val == 1 else 3
        ax3.scatter(
            j,
            i,
            s=20,
            marker="s",
            edgecolors="#a7a7b3" if ix == 1 else "none",
            linewidth=0.6,
            c=colors[ix],
        )
for gene, g in l.groupby("protein"):
    mid = g.index.to_numpy().mean()
    if len(g) == 1:
        ax3.annotate(
            gene,
            (mid, -0.49),
            (mid, -1.34),
            textcoords="data",
            ha="center",
            fontsize=7,
            arrowprops=dict(arrowstyle="-", lw=0.5),
            annotation_clip=False,
        )
    else:
        ax3.text(mid, -0.9, gene, ha="center", fontsize=8)
    if min(g.index) > 0:
        ax3.axvline(min(g.index) - 0.5, c="#868798", lw=0.6)
ax3.set(
    xticks=[], yticks=range(5), yticklabels=labels, xlim=(-0.6, 45.6), ylim=(4.5, -0.5)
)
ax3.tick_params(length=0, pad=6)
for axx in (ax2, ax3):
    axx.spines[:].set_visible(False)
ax3.legend(
    [
        Line2D(
            [],
            [],
            marker="s",
            ms=5,
            linestyle="",
            mec="#adadb6" if i == 1 else color,
            mfc=color,
        )
        for i, color in enumerate(colors)
    ],
    ["No 51-base target", "No match", "One pair", "Two or more pairs"],
    frameon=False,
    ncol=4,
    loc="upper center",
    bbox_to_anchor=(0.5, -0.09),
    handletextpad=0.16,
    columnspacing=0.8,
    fontsize=7.5,
)
fig.savefig("Toolik.pdf")
fig.savefig("Toolik.png", dpi=180)
