"""Publish searchable tables and losslessly archive their PNG pages by sheet."""

import csv, os, zipfile, shutil
from pathlib import Path
import fitz


def collect(render, dest):
    dest.mkdir(exist_ok=True, parents=True)
    records = list(csv.DictReader((render / "Pages.tsv").open(), delimiter="\t"))
    assert [r["Table"] for r in records] == sorted([f"S{i:02}" for i in range(1, 25)] + ["S09b", "S18b"])
    for rec in records:
        key = rec["Table"]
        path = render / key
        n = int(rec["Pages"])
        pdf = path / (key + ".pdf")
        with fitz.open(pdf) as doc:
            assert len(doc) == n
            intervals = []
            import re

            for p in doc:
                txt = p.get_text()
                m = re.search(r"Worksheet rows (\d+)–(\d+)", txt)
                assert m, (key, p.number)
                intervals.append(tuple(map(int, m.groups())))
            assert intervals[0][0] == 4
            assert all(a[1] + 1 == b[0] for a, b in zip(intervals, intervals[1:]))
            assert intervals[-1][1] - 3 == int(rec["Data rows"]), (key, intervals[-1])
        shutil.copyfile(pdf, dest / pdf.name)
        arc = dest / (key + "-PNG.zip")
        files = sorted(path.glob("*.png"))
        assert len(files) == n
        with zipfile.ZipFile(arc, "w", compression=zipfile.ZIP_STORED) as z:
            for i, f in enumerate(files, 1):
                assert f.name == f"{key}-{i:04d}.png"
                z.write(f, f.name)
        with zipfile.ZipFile(arc) as z:
            assert not z.testzip()
        print(key, n, flush=True)
    shutil.copyfile(render / "Pages.tsv", dest / "Pages.tsv")


if __name__ == "__main__":
    collect(
        Path(os.environ["cache"]) / "render",
        Path(os.environ["out"]) / "Tables" / "Pages",
    )
