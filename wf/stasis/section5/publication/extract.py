import os, json, zipfile, re
from lxml import etree as E
from pathlib import Path
from openpyxl.utils import column_index_from_string as idx


def txt(e):
    return "".join(x.text or "" for x in e.iter("{*}t"))


def extract(f, i, j, key, report=True, precision=8):
    out = Path(os.environ["cache"]) / "rows" / (key + ".jsonl")
    with zipfile.ZipFile(f) as z, out.open("w") as w:
        ss = (
            [txt(e) for e in E.fromstring(z.read("xl/sharedStrings.xml"))]
            if "xl/sharedStrings.xml" in z.namelist()
            else []
        )
        count = 0
        cells = 0
        types = set()
        for _, row in E.iterparse(
            z.open(f"xl/worksheets/sheet{j}.xml"), events=["end"], tag="{*}row"
        ):
            vals = []
            for c in row.iterchildren("{*}c"):
                ix = idx(re.match("[A-Z]+", c.get("r"))[0])
                t = c.get("t", "n")
                v = c.findtext("{*}v", "")
                if t == "inlineStr":
                    v = txt(c)
                if t == "s":
                    v = ss[int(v)]
                if not v:
                    continue
                types.add(t)
                cells += 1
                if t == "n" and ("." in v or "E" in v.upper()):
                    v = format(float(v), f".{precision}g")
                if t == "b":
                    v = ["FALSE", "TRUE"][int(v)]
                vals.extend([""] * (ix - len(vals) - 1))
                vals.append(v)
            if vals:
                w.write(
                    json.dumps([int(row.get("r")), vals], ensure_ascii=False) + "\n"
                )
                count += 1
            row.clear()
            while row.getprevious() is not None:
                del row.getparent()[0]
        if report:
            print(key, count, cells, ",".join(sorted(types)), sep="\t", flush=True)


if __name__ == "__main__":
    import concurrent.futures

    items = []
    number = 0
    # Tables 9 and 18 each have a second worksheet, S9b and S18b.
    for a, count in enumerate([7, 3, 2, 1, 4, 3, 1, 5], 1):
        book = "corrected/sup_table_" + str(a) + ".xlsx"
        with zipfile.ZipFile(book) as z:
            sheets = E.fromstring(z.read("xl/workbook.xml")).find("{*}sheets")
            assert len(sheets) == count
            for j, tab in enumerate(sheets, 1):
                m = re.match(r"S(\d+)(b?) -", tab.get("name"))
                number += not m[2]
                assert int(m[1]) == number, tab.get("name")
                items.append((book, a, j, f"S{number:02}{m[2]}"))
    assert [k for *_, k in items] == sorted([f"S{i:02}" for i in range(1, 25)] + ["S09b", "S18b"])
    with concurrent.futures.ProcessPoolExecutor(7) as ex:
        for x in [ex.submit(extract, *v) for v in items]:
            x.result()
