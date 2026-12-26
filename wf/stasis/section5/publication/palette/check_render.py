"""Check the location of each coloured site in the rendered PDF at print size."""

import sys
import csv
from pathlib import Path
import fitz
import numpy as np
from PIL import Image
from scipy.spatial.distance import pdist, squareform

d = Path(sys.argv[1])
plot = d / "plot"


def read(f):
    return list(csv.DictReader(f.open(), delimiter="\t"))


output = Path(sys.argv[2])


def lum(col):
    a = col / 255.0
    return np.where(a <= 0.04045, a / 12.92, ((a + 0.055) / 1.055) ** 2.4) @ np.array(
        [0.2126, 0.7152, 0.0722]
    )


with fitz.open(plot / "Figure-7.pdf") as doc, output.open("w") as w:
    page = doc[0]
    scale = 600 / 72
    info = page.get_image_info()
    assert len(info) == 3
    writer = csv.writer(w, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "protein",
            "pos",
            "min_marker_luminance",
            "max_local_luminance",
            "nearest_CA_mm",
        ]
    )
    for mod in ("Mtr8", "TyrRS", "MCM"):
        ca = [
            r
            for r in read(plot / "work" / (mod + "-coords.tsv"))
            if r["variable"] == "True"
        ]
        points = np.array([[float(r["cx"]), 1 - float(r["cy"])] for r in ca])
        sw, sh = Image.open(plot / "work" / (mod + "-sticks.png")).size
        model = Image.open(plot / (mod + ".png"))
        mw, mh = model.size
        if mod != "Mtr8":
            # Use the actual crop of the composite. The stick layer is in full-frame coordinates.
            from ast import literal_eval

            log = (plot / "work" / (mod + ".log")).read_text().splitlines()[-1]
            x, y, x1, y1 = literal_eval(log[log.index("(") : log.index(")") + 1])
            bbox = Image.open(plot / "work" / (mod + "-sticks.png")).getbbox()
            b = round(sw * 0.018)
            x, y = min(x, bbox[0]) - b, min(y, bbox[1]) - b
            assert (max(x1, bbox[2]) + b - x, max(y1, bbox[3]) + b - y) == model.size
            points = (points * [sw, sh] - [x, y]) / [mw, mh]
        # Cairo pads images to integer device coordinates. Recover the exact
        # drawing rectangle from image8/showMono and panel D's R coordinates.
        cx, cy, width, height = {
            "Mtr8": (177, 872, 333, 410),
            "TyrRS": (1030, 980, 220, 213),
            "MCM": (1030, 753, 223, 196),
        }[mod]
        px = page.rect.width / 1200
        py = page.rect.height / (699 * 1612 / 685)
        width = min(width, height * mw / mh)
        height = width * mh / mw
        x, y = (cx - width / 2) * px, (1612 - cy - height / 2) * py
        x1, y1 = x + width * px, y + height * py
        (item,) = [
            v
            for v in info
            if fitz.Rect(v["bbox"]).contains(fitz.Point(cx * px, (1612 - cy) * py))
        ]
        assert np.max(np.abs(np.array(item["bbox"]) - [x, y, x1, y1])) < 1.1
        points = points * [x1 - x, y1 - y] + [x, y]
        distance = squareform(pdist(points)) * 25.4 / 72
        np.fill_diagonal(distance, np.inf)
        clip = page.get_pixmap(
            matrix=fitz.Matrix(scale, scale), clip=fitz.Rect(item["bbox"])
        )
        rgb = np.frombuffer(clip.samples, dtype=np.uint8).reshape(
            (clip.height, clip.width, 3)
        )
        n = 0
        for r, (u, v), gap in zip(ca, points, distance.min(1), strict=True):
            i, j = np.rint(np.array([u, v]) * scale - [clip.x, clip.y]).astype(int)
            patch = rgb[j - 6 : j + 7, i - 6 : i + 7].astype(float)
            pixels = patch[
                (patch[:, :, 2] > 1.5 * np.maximum(patch[:, :, 0], patch[:, :, 1]))
            ]
            if not len(pixels):
                print("Missing", r["group"], r["pos"])
                continue
            n += 1
            writer.writerow(
                [
                    r["group"],
                    r["pos"],
                    round(lum(pixels).min(), 4),
                    round(lum(rgb[j - 18 : j + 19, i - 18 : i + 19]).max(), 4),
                    round(gap, 3),
                ]
            )
        print(mod, n, len(ca), "nearest marker centres (mm)", round(distance.min(), 3))
        assert n == len(ca)
