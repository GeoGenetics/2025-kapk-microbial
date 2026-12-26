"""Check Figure 7 colour keys under simulated dichromacy. Values refer to base tones before lighting."""

from pathlib import Path
import csv, sys
import numpy as np
from colorspacious import cspace_convert
from colorspacious.cvd import machado_et_al_2009_matrix
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import to_rgb
from PIL import Image
import fitz

root = Path(__file__).resolve().parents[1]
source = Path(sys.argv[1])
dest = Path(sys.argv[2])
dest.mkdir(exist_ok=True, parents=True)


def read(tab):
    return list(csv.DictReader(tab.open(), delimiter="\t"))


pub = read(root / "palette/published-figures.tsv")
ref = {(r["study"], r["figure"]): r for r in pub}
sel = read(root / "plot/subunits.tsv")
assert len(sel) == 10 and len(ref) == 14 and len(set(k[0] for k in ref)) == 6
for row in sel:
    assert "#" + row["hex"] in ref[row["study"], row["figure"]].values()


def linear(x):
    return np.where(x <= 0.04045, x / 12.92, ((x + 0.055) / 1.055) ** 2.4)


def gamma(x):
    return np.where(x <= 0.0031308, 12.92 * x, 1.055 * x ** (1 / 2.4) - 0.055)


def simulate(x, mode):
    if mode == "normal":
        return x
    v = linear(x)
    if mode == "grey":
        return gamma(
            np.repeat((v @ np.array([0.2126, 0.7152, 0.0722]))[..., None], 3, axis=-1)
        )
    return gamma(np.clip(v @ machado_et_al_2009_matrix(mode, 100).T, 0, 1))


def metrics(col):
    lum = linear(col) @ np.array([0.2126, 0.7152, 0.0722])
    ratio = (np.maximum(lum[1:], lum[0]) + 0.05) / (np.minimum(lum[1:], lum[0]) + 0.05)
    lab = cspace_convert(col, "sRGB1", "CIELab")
    return ratio, np.linalg.norm(lab[1:] - lab[0], axis=1)


modes = ["normal", "protanomaly", "deuteranomaly", "tritanomaly", "grey"]
old = [
    "C79A4A",
    "8975B1",
    "287FA7",
    "B0B998",
    "398675",
    "CA7761",
    "394B73",
    "A17094",
    "4D917D",
    "8872A0",
]
fig, axes = plt.subplots(
    1, 2, figsize=(10.8, 5.9), gridspec_kw={"width_ratios": [1, 1.28]}
)
a, b = axes
a.set(xlim=(-2.1, 6.1), ylim=(-0.5, 15))
a.axis("off")
b.set(xlim=(-2.35, 11.1), ylim=(-0.5, 13))
b.axis("off")
for j, r in enumerate(pub):
    a.text(
        -0.1,
        13.4 - j,
        r["study"] + " " + r["figure"],
        fontsize=8,
        ha="right",
        va="center",
    )
    for n in range(6):
        hex = r.get("hue" + str(n + 1))
        if hex:
            a.add_patch(Rectangle((n, 13 - j), 0.93, 0.82, color=hex, linewidth=0))
a.text(-2, 14.4, "Sampled Nature figures", weight="bold", fontsize=10)
with (dest / "contrast.tsv").open("w") as stream:
    print(
        "version",
        "simulation",
        "ribbon",
        "contrast_ratio",
        "Lab_distance",
        file=stream,
        sep="\t",
    )
    for q, (label, colours) in enumerate(
        [("v20", ["DF0B2C", *old]), ("v21", ["170E40", *[r["hex"] for r in sel]])]
    ):
        y = 12 - q * 6.4
        b.text(-2.2, y, label, weight="bold", fontsize=10)
        names = ["Sites", *[r["protein"] for r in sel]]
        for k, name in enumerate(names):
            b.text(k + 0.46, y, name, va="bottom", ha="center", fontsize=7.5)
        for j, m in enumerate(modes):
            cols = simulate(np.array([to_rgb("#" + c) for c in colours]), m)
            b.text(
                -0.13,
                y - j - 0.6,
                ["Original", "Protan", "Deutan", "Tritan", "Greyscale"][j],
                ha="right",
                va="center",
                fontsize=8,
            )
            for k, c in enumerate(cols):
                b.add_patch(Rectangle((k, y - j - 1), 0.93, 0.81, color=c, linewidth=0))
            contrast, delta = metrics(cols)
            for k in range(len(contrast)):
                print(
                    label,
                    m,
                    names[k + 1],
                    round(contrast[k], 2),
                    round(delta[k], 2),
                    sep="\t",
                    file=stream,
                )
            print(
                label,
                m,
                "min contrast",
                round(min(contrast), 2),
                "min Lab distance",
                round(min(delta), 1),
            )
fig.tight_layout()
fig.savefig(dest / "Published-palettes.pdf", bbox_inches="tight")
fig.savefig(dest / "Published-palettes.png", dpi=150, bbox_inches="tight")
plt.close(fig)
with fitz.open(source / "Figure-7.pdf") as doc:
    page = doc[0]
    text = page.get_text()
    assert all(t in text.splitlines() for t in "ABCDE")
    for m in modes[1:]:
        pix = page.get_pixmap(dpi=165)
        arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(
            (pix.height, pix.width, 3)
        )
        out = np.empty_like(arr)
        for i in range(0, len(arr), 128):
            out[i : i + 128] = np.rint(
                simulate(arr[i : i + 128] / 255, m) * 255
            ).astype(np.uint8)
        Image.fromarray(out).save(dest / (m + ".png"))
