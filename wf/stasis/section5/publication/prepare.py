from pathlib import Path
import os, hashlib, shutil, zipfile, openpyxl
from lxml import etree as ET


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


dest = Path("corrected")
inp = Path(os.environ["input"])
note = "Community catalogue only. The bin_32 in this table is distinct from the 119_50 bin_32 in Fig. 7. Bin numbers are specific to each AMBER run."
for line in Path(__file__).with_name("workbook.sha256").read_text().splitlines():
    expected, f = line.split()
    src = inp / f
    dst = dest / f
    assert sha(src) == expected
    if f == "sup_table_2.xlsx":
        # S8, ERR2281798. The unit in the deposited metadata has a replacement
        # character. The other ten Bundera entries and PMC10463829 give µm.
        xml = "xl/worksheets/sheet1.xml"
        bad, good = b"0.2&#65533;m filters", b"0.2&#181;m filters"
        with zipfile.ZipFile(src) as z, zipfile.ZipFile(dst, "w") as new:
            for info in z.infolist():
                dat = z.read(info)
                if info.filename == xml:
                    assert dat.count(bad) == 1 and dat.count(good) == 10
                    dat = dat.replace(bad, good)
                new.writestr(info, dat)
        with zipfile.ZipFile(src) as z, zipfile.ZipFile(dst) as y:
            assert z.namelist() == y.namelist()
            for n in z.namelist():
                original = z.read(n)
                assert y.read(n) == (original.replace(bad, good) if n == xml else original)
        book = openpyxl.load_workbook(dst, read_only=True)
        assert book.worksheets[0]["A523"].value == "ERR2281798"
        assert "0.2µm filters" in book.worksheets[0]["M523"].value
        book.close()
        continue
    if f != "sup_table_7.xlsx":
        shutil.copy2(src, dst)
        assert sha(dst) == expected
        continue
    with zipfile.ZipFile(src) as z, zipfile.ZipFile(dst, "w") as new:
        for info in z.infolist():
            dat = z.read(info)
            if info.filename == "xl/worksheets/sheet1.xml":
                t = ET.fromstring(dat)
                ns = "{" + t.nsmap[None] + "}"
                data = t.find(ns + "sheetData")
                assert not t.findall(".//" + ns + 'c[@r="A2"]')
                row = data.find(ns + 'row[@r="2"]')
                if row is None:
                    row = ET.Element(ns + "row", r="2")
                    data.insert(1, row)
                assert not list(row)
                row.set("ht", "26")
                row.set("customHeight", "1")
                c = ET.SubElement(row, ns + "c", r="A2", t="inlineStr")
                ET.SubElement(ET.SubElement(c, ns + "is"), ns + "t").text = note
                mc = ET.Element(ns + "mergeCells", count="1")
                ET.SubElement(mc, ns + "mergeCell", ref="A2:K2")
                assert not t.findall(ns + "mergeCells")
                t.insert(t.index(t.find(ns + "autoFilter")) + 1, mc)
                dat = ET.tostring(t, encoding="utf-8")
            new.writestr(info, dat)
    with zipfile.ZipFile(src) as z, zipfile.ZipFile(dst) as y:
        assert z.namelist() == y.namelist()
        assert [n for n in z.namelist() if z.read(n) != y.read(n)] == [
            "xl/worksheets/sheet1.xml"
        ]
    a = openpyxl.load_workbook(src).active
    b = openpyxl.load_workbook(dst).active
    assert (
        b["A2"].value == note
        and a.auto_filter.ref == b.auto_filter.ref
        and a.freeze_panes == b.freeze_panes
    )
    for row in a:
        for cell in row:
            if cell.row != 2:
                assert (cell.value, cell.style_id) == (
                    b[cell.coordinate].value,
                    b[cell.coordinate].style_id,
                )
    assert b["A19"].value == "bin_32" and b["B19"].value == 80.08
for f in dest.glob("*.xlsx"):
    shutil.copy2(f, Path(os.environ["out"]) / "Tables" / f.name)
print("Verified 8 workbook copies, S8 M523 and S19 A2 only. Sources unchanged.")
