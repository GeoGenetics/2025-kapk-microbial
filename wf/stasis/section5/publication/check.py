"""Cross-check all table files, page archives, and figure pairs."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv, hashlib, sys, zipfile
import fitz
from PIL import Image


def hash_file(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check_sheet(record):
    k = record["Table"]
    n = int(record["Pages"])
    with (
        fitz.open(pages / (k + ".pdf")) as doc,
        zipfile.ZipFile(pages / (k + "-PNG.zip")) as z,
    ):
        assert len(doc) == n and len(z.namelist()) == n
        assert z.testzip() is None
        for i, p in enumerate(doc, 1):
            with z.open(f"{k}-{i:04d}.png") as f, Image.open(f) as im:
                assert im.size == (round(p.rect.width * 2), round(p.rect.height * 2))
                im.verify()
    return int(record["Data rows"]), n


if __name__ == "__main__":
    out = Path(sys.argv[1]).resolve()
    pages = out / "Tables/Pages"
    entries = list(csv.DictReader((pages / "Pages.tsv").open(), delimiter="\t"))
    assert [r["Table"] for r in entries] == sorted([f"S{i:02}" for i in range(1, 25)] + ["S09b", "S18b"])
    with ThreadPoolExecutor(5) as pool:
        counts = list(pool.map(check_sheet, entries))
    total, number = map(sum, zip(*counts))
    assert total == 170890  # 170,120 data rows in S1-S24, plus 748 in S9b and 22 in S18b
    assert [int(r["Data rows"]) for r in entries if r["Table"]=="S19"] == [185]
    print("Worksheets", len(entries), "rows", total, "PNG pages", number)
    for f in out.rglob("*.png"):
        with Image.open(f) as im, fitz.open(f.with_suffix(".pdf")) as pdf:
            assert len(pdf) == 1
            r = pdf[0].rect
            assert abs((im.width / im.height) / (r.width / r.height) - 1) < 0.002, f
            im.verify()
    assert len(list((out / "Extended-Data").glob("*.png"))) == 11
    assert len(list((out / "Tables/Inline").glob("*.png"))) == 4
    assert len(list((out / "Tables").glob("*.xlsx"))) == 14
    for f in out.rglob("*.xlsx"):
        with zipfile.ZipFile(f) as z:
            assert z.testzip() is None
    with fitz.open(out / "Extended-Data/Extended-Data-1-11.pdf") as doc:
        assert len(doc) == 11
    with fitz.open(out / "Tables/Inline/Tables-6.1-6.4.pdf") as doc:
        assert len(doc) == 4
    dest = out / "Verification/SHA256SUMS"
    paths = sorted(p for p in out.rglob("*") if p.is_file() and p != dest)
    with ThreadPoolExecutor(4) as pool, dest.open("w") as f:
        for path, digest in zip(paths, pool.map(hash_file, paths)):
            print(digest, path.relative_to(out), sep="  ", file=f)
    print("Files verified and hashed", len(paths))
