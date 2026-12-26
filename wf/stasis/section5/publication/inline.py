"""Export the four in-text SI tables from the proposed revision of the document."""

import json, re, os
from pathlib import Path
import fitz, openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from tables import table_font, face, wrap, width, size


def txt(p):
    runs = (
        t["textRun"]
        for t in p.get("paragraph", {}).get("elements", [])
        if "textRun" in t
    )
    return "".join(
        t.get("content", "") for t in runs if not t.get("suggestedDeletionIds")
    ).strip()


def read(path):
    body = json.loads(path.read_text())["tabs"][0]["documentTab"]["body"]["content"]
    tables = {}
    captions = {}
    key = None
    for p in body:
        s = txt(p)
        if re.match(r"^Table 6\.[1-4] \|", s):
            key = s.split(" |")[0].split()[1]
            tables[key] = []
            captions[key] = s.split(" | ", 1)[1]
        elif "table" in p and key:
            t = p["table"]
            rows = [
                [" ".join(map(txt, c["content"])).strip() for c in r["tableCells"]]
                for r in t["tableRows"]
            ]
            assert all(len(r) == t["columns"] for r in rows)
            tables[key].append(rows)
        elif s.startswith("OL assigns a separate rate"):
            captions["6.1"] += " " + s
    assert {k: [len(t) for t in v] for k, v in tables.items()} == {
        "6.1": [5, 5],
        "6.2": [23],
        "6.3": [12],
        "6.4": [20],
    }
    return tables, captions


def create(source, out):
    font = table_font(face)
    pdfmetrics.registerFont(TTFont(face, font))
    tabs, caps = read(source)
    out.mkdir(exist_ok=True, parents=True)
    book = openpyxl.Workbook()
    book.remove(book.active)
    bundle = fitz.open()
    for key, parts in tabs.items():
        name = "Table-" + key
        sheet = book.create_sheet(name)
        title, body = caps[key].split(". ", 1)
        n = len(parts[0][0])
        ww = [
            max(width(row[i]) for table in parts for row in table) + 18
            for i in range(n)
        ]
        W = max(545, round(sum(ww)) + 60)
        widths = [x + (W - 60 - sum(ww)) / n for x in ww]
        for j, w in enumerate(widths, 1):
            sheet.column_dimensions[get_column_letter(j)].width = max(16, w / 4.55)

        def merged(line, txt, ht, sz):
            sheet.merge_cells(
                start_row=line, start_column=1, end_row=line, end_column=n
            )
            cell = sheet.cell(line, 1, txt)
            cell.font = Font(name="Arial", size=sz, bold=sz > 10, color="182C39")
            sheet.row_dimensions[line].height = ht
            cell.alignment = Alignment(wrap_text=True, vertical="center")

        merged(1, "Table " + key + " | " + title, 36, 13)
        merged(2, body, 16 * (len(wrap(body, W - 100)) + 1), 10)
        desc = wrap(body, W - 60)
        H = 94 + len(desc) * 12 + sum(17 * len(t) + 23 for t in parts)
        pdf = Canvas(str(out / (name + ".pdf")), pagesize=(W, H), invariant=1)
        pdf.setTitle("Table " + key + " | " + title)
        pdf.setFillColorRGB(0.08, 0.15, 0.22)
        title = "Table " + key + "  |  " + title
        pdf.setFont(face, min(12, (W - 60) * size / width(title)))
        pdf.drawString(30, H - 30, title)
        y = H - 52
        pdf.setFont(face, size)
        for t in desc:
            pdf.drawString(30, y, t)
            y -= 12
        y -= 11
        line = 4
        for part, block in enumerate(parts):
            if key == "6.1":
                label = [
                    "Conditional ages and probability that bin_93 is younger",
                    "Substitution rates and ratios",
                ][part]
                merged(line, label, 21, 11)
                line += 1
                pdf.drawString(30, y, label)
                y -= 12
            for r, row in enumerate(block):
                pdf.setFillColorRGB(
                    *(
                        (0.86, 0.9, 0.91)
                        if not r
                        else ((0.959, 0.967, 0.973) if r % 2 == 0 else (1, 1, 1))
                    )
                )
                pdf.rect(30, y - 17, W - 60, 17, stroke=0, fill=1)
                pdf.setFillColorRGB(0.08, 0.15, 0.22)
                x = 30
                for j, s in enumerate(row):
                    cell = sheet.cell(line, j + 1, s)
                    cell.font = Font(name="Arial", size=10, bold=r == 0)
                    if r == 0 or r % 2 == 0:
                        cell.fill = PatternFill(
                            "solid", fgColor="DBE5E8" if r == 0 else "F5F7F9"
                        )
                    pdf.drawString(x + 6, y - 11.5, s)
                    x += widths[j]
                sheet.row_dimensions[line].height = 18
                line += 1
                y -= 17
            pdf.setStrokeColorRGB(0.27, 0.34, 0.39)
            pdf.setLineWidth(0.45)
            pdf.line(30, y, W - 30, y)
            y -= 20
            line += 1
        assert y >= 0
        pdf.showPage()
        pdf.save()
        with fitz.open(out / (name + ".pdf")) as doc:
            content = doc[0].get_text()
            for tab in parts:
                for row in tab:
                    for s in row:
                        assert s in content, (key, s)
            doc[0].get_pixmap(dpi=450).save(out / (name + ".png"))
            bundle.insert_pdf(doc)
    bundle.save(out / "Tables-6.1-6.4.pdf")
    book.save(out / "Tables-6.1-6.4.xlsx")
    check = openpyxl.load_workbook(out / "Tables-6.1-6.4.xlsx")
    for key, parts in tabs.items():
        rows = list(check["Table-" + key].values)
        for block in parts:
            for row in block:
                assert tuple(x or None for x in row) in rows
    print("Inline tables verified against the proposed SI view.")


if __name__ == "__main__":
    create(
        Path(os.environ["root"]) / "inputs/si-export-20261219/si.json",
        Path(os.environ["out"]) / "Tables" / "Inline",
    )
