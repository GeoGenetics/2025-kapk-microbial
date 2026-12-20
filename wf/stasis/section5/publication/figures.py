"""Assemble the current Extended Data set and retain the original vector artwork."""

import fitz, os, shutil, csv, zipfile, gzip
from pathlib import Path
from PIL import Image

root = Path(os.environ["root"])
sec = Path(os.environ["sec"])
out = Path(os.environ["out"])
prior = root / "previous-nature-submission/supplementary/figures"
sources = [prior / f"supp-fig-{n}.pdf" for n in range(1, 10)] + [
    sec / "Section5-full-tree.pdf",
    sec / "hyphy/editorial/Mtr-gene-order.pdf",
    Path(os.environ["cache"]) / "toolik/Toolik.pdf",
]
data = out / "Supplementary-Data"
data.mkdir(exist_ok=True)
atlas = sec / "figure7-mch/ring-v14/Protein-atlas.zip"
with zipfile.ZipFile(atlas) as z:
    assert z.testzip() is None
    for name, n in [
        ("All-positions-20.tsv.gz", 484288),
        ("All-genes.tsv", 2079),
        ("Affected-60.tsv", 60),
        ("Sites-220.tsv", 220),
    ]:
        with z.open(name) as f:
            count = (
                sum(
                    1
                    for line in (
                        gzip.GzipFile(fileobj=f) if name.endswith(".gz") else f
                    )
                )
                - 1
            )
            assert count == n, (name, count)
    # One row per category and sensitivity model. Validate the complete grid.
    tests = list(
        csv.DictReader(z.read("Enrichment.tsv").decode().splitlines(), delimiter="\t")
    )
    methods = {x["model"] for x in tests}
    terms = {x["term"] for x in tests}
    assert len(terms) == 80 and len(methods) == 4
    assert len(tests) == len({(x["term"], x["model"]) for x in tests}) == 320
    assert all(float(x["q"]) >= 0.05 for x in tests)
    for name in ["Sites-220.pdf", "Protein-atlas.xlsx"]:
        assert z.read(name) == (atlas.parent / name).read_bytes()
shutil.copy2(atlas, data / "Supplementary-Data-1.zip")
shutil.copy2(atlas.with_suffix(".xlsx"), data / "Protein-atlas.xlsx")
shutil.copy2(sec / "gene-contig-damage/Contig-damage.xlsx", data / "Contig-damage.xlsx")
combined = fitz.open()
toc = []
for n, path in enumerate(sources + [atlas.parent / "Sites-220.pdf"], 1):
    if n <= 11:
        dst = out / "Extended-Data" / f"Extended-Data-{n:02}"
    elif n == 12:
        dst = out / "Supplementary-Figures" / "Figure-6-1"
    else:
        dst = data / "Sites-220"
    dst.parent.mkdir(exist_ok=True)
    shutil.copyfile(path, dst.with_suffix(".pdf"))
    with fitz.open(path) as doc:
        assert len(doc) == 1
        page = doc[0]
        text = page.get_text()
        if n == 10:
            assert all(
                s in text for s in ("bin_32", "bin_93", "GCA_963719035", "CH1", "TP2")
            )
        if n == 11:
            assert all(("Mtr" + s) in text for s in "EDCBAFGH")
        if n == 12:
            assert {"A", "B", "C"} <= set(text.splitlines())
            assert "Wet sedge" in text and "Tussock" in text
        d = min(600, int(10000 * 72 / max(page.rect.width, page.rect.height)))
        pix = page.get_pixmap(dpi=d, alpha=False)
        pix.save(dst.with_suffix(".png"))
        with Image.open(dst.with_suffix(".png")) as im:
            assert im.size == (pix.width, pix.height)
            im.verify()
        if n <= 11:
            combined.insert_pdf(doc)
            toc.append([1, f"Extended Data Fig. {n}", n])
        print(n, d, pix.width, pix.height, flush=True)
combined.set_toc(toc)
combined.save(out / "Extended-Data/Extended-Data-1-11.pdf", garbage=3, deflate=True)
