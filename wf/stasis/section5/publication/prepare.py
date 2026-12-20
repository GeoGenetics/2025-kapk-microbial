from pathlib import Path
import subprocess, os, hashlib, shutil, zipfile, openpyxl
from lxml import etree as ET


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


dest = Path("corrected")
inp = Path(os.environ["input"])
repo = Path(__file__).resolve().parents[4]
catalogue = repo / "wf/binning/catalogue.tsv"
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
    # Rebuild S19 from the current runs. The input archive is read-only.
    subprocess.run([os.environ.get("RSCRIPT", "Rscript"),
                    str(repo / "analysis/scripts/generate_mag_table.R"),
                    str(catalogue), "binning"], check=True)
    shutil.copyfile(Path("binning/tables") / f, dst)
    ws = openpyxl.load_workbook(dst, read_only=True).active
    rows = list(ws.values)[3:]
    assert len(rows) == 185 and len({r[:2] for r in rows}) == 185
    assert {r[:2] for r in rows if r[2]} == {
        ("119_50", "bin_32"), ("long_unmerged", "bin_93")
    }
    assert sum(r[4] >= 50 and r[5] < 10 for r in rows) == 84
    assert sum(r[4] >= 90 and r[5] < 5 for r in rows) == 41
for f in dest.glob("*.xlsx"):
    shutil.copy2(f, Path(os.environ["out"]) / "Tables" / f.name)
print("Verified 8 workbook copies, S8 M523 and regenerated S19. Sources unchanged.")
