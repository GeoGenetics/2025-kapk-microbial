import pandas as pd, numpy as np
from PIL import Image

names = ["Mtr8", "TyrRS", "MCM"]
sites = pd.concat(
    [pd.read_csv("work/" + name + "-sites.tsv", sep="\t") for name in names]
)
assert sites.groupby("model").size().to_dict() == {"Mtr8": 37, "TyrRS": 21, "MCM": 4}
sites.to_csv("Highlights.tsv", sep="\t", index=False)
# Anchor labels to the nearest visible eligible, non-variable helical or loop residue of their own chain.
d = pd.read_csv("work/Mtr8-coords.tsv", sep="\t")
im = Image.open("Mtr8.png")
w, h = im.size
colors = dict(
    E="C79A4A",
    D="8975B1",
    C="287FA7",
    B="B0B998",
    A="398675",
    F="CA7761",
    G="394B73",
    H="A17094",
)
labels = []
coords = {
    "H": (399, 148, 290, 120),
    "A": (191, 413, 102, 330),
    "D": (235, 514, 290, 359),
    "B": (464, 492, 587, 441),
    "F": (475, 660, 586, 644),
    "C": (95, 810, 63, 943),
    "E": (239, 827, 214, 947),
    "G": (358, 855, 471, 940),
}
pix = np.asarray(im).astype(float)
for c, (xx, yy, u, v) in coords.items():
    base = np.array([int(colors[c][j : j + 2], 16) for j in [0, 2, 4]])
    g = d[(d.group == "Mtr" + c) & d.eligible & ~d.variable]
    ix = (g.cx * w).astype(int)
    iy = ((1 - g.cy) * h).astype(int)
    rgb = pix[iy, ix, :3]
    diff = np.linalg.norm(
        rgb / np.maximum(1, rgb.sum(axis=1, keepdims=True)) - base / base.sum(), axis=1
    )
    err = np.hypot(g.cx * 800 - xx, (1 - g.cy) * 963 - yy)
    valid = (diff < 0.055) & (pix[iy, ix, 3] > 230)
    assert valid.any()
    r = g.loc[err[valid].idxmin()]
    print(c, r.pos, round(r.cx * 800), round((1 - r.cy) * 963), round(err[valid].min()))
    labels.append(["Mtr" + c, r.pos, r.cx, r.cy, u / 800, 1 - v / 963, "#" + colors[c]])
pd.DataFrame(labels, columns=["sub", "pos", "sx", "sy", "lx", "ly", "col"]).to_csv(
    "Leaders.tsv", sep="\t", index=False
)
