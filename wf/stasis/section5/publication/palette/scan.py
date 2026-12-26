"""Recompute the six most frequent chromatic RGBs separated by 20 Lab units."""

from pathlib import Path
import csv, hashlib, sys
import numpy as np
from colorspacious import cspace_convert
from PIL import Image

manifest = Path(__file__).with_name("published-figures.tsv")
# Use local copies of the 685-pixel-wide PNG files named <study><figure>.png.
# Image URLs and hashes are pinned. The publisher's artwork is not redistributed.
for row in csv.DictReader(manifest.open(), delimiter="\t"):
    p = Path(sys.argv[1]) / (row["study"] + row["figure"] + ".png")
    assert hashlib.sha256(p.read_bytes()).hexdigest() == row["sha256"]
    im = Image.open(p).convert("RGBA")
    data = np.asarray(im).reshape(-1, 4).astype(float)
    rgb = data[:, :3]
    pixels = rgb[(data[:, 3] >= 245) & (np.ptp(rgb, axis=1) > 26)]
    assert len(pixels) == int(row["saturated_pixels"])
    uniq, counts = np.unique(pixels, return_counts=True, axis=0)
    lab = cspace_convert(uniq / 255, "sRGB1", "CIELab")
    chosen = []
    for j in np.argsort(-counts):
        if all(np.linalg.norm(lab[j] - lab[k]) >= 20 for k in chosen):
            chosen.append(j)
        if len(chosen) == 6:
            break
    colours = ["#%02X%02X%02X" % tuple(uniq[j].astype(int)) for j in chosen]
    assert colours == [row[f"hue{j + 1}"] for j in range(len(chosen))]
    print(p.name, *colours)
