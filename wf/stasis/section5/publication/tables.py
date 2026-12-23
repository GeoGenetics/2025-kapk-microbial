"""Paginate every row. Each table has one searchable PDF and one PNG per page."""

import argparse, concurrent.futures, json, os, subprocess
from functools import lru_cache
from pathlib import Path
import fitz
from PIL import Image
from reportlab import rl_config
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

rl_config.useA85 = 0
rl_config.invariant = 1
face = "DejaVuSans"
size = 8.5


def table_font(name):
    # The figure uses a separate fontconfig profile for Arial.
    if name == face and os.environ.get("KAPK_TABLE_FONT"):
        return os.environ["KAPK_TABLE_FONT"]
    return subprocess.check_output(
        ["fc-match", "-f", "%{file}", name], text=True,
        env={k: v for k, v in os.environ.items() if k != "FONTCONFIG_FILE"},
    )


@lru_cache(maxsize=180000)
def width(s):
    return pdfmetrics.stringWidth(s, face, size)


def wrap(txt, limit):
    result = []
    for s in txt.splitlines() or [""]:
        while width(s) > limit:
            lo, hi = 0, len(s)
            while hi - lo > 1:
                k = (lo + hi) // 2
                if width(s[:k]) <= limit:
                    lo = k
                else:
                    hi = k
            cut = s.rfind(" ", 0, lo + 1)
            if cut < lo // 2:
                cut = lo
            assert cut > 0
            result.append(s[:cut])
            s = s[cut:].lstrip()
        result.append(s)
    return result


def layout(rows, key):
    title = rows.pop(0)[1][0]
    # S19, S09b and S18b have a description row between the title and the header.
    note = rows.pop(0)[1][0] if key in ("S19", "S09b", "S18b") else ""
    labels = rows.pop(0)[1]
    numeric = [True] * len(labels)
    widths = [max(43, min(103, width(l) + 12)) for l in labels]
    glyphs = set(title + note + "".join(labels))
    for ix, cells in rows:
        if len(cells) > len(labels):
            raise ValueError((key, ix, cells))
        for i, s in enumerate(cells):
            if not s:
                continue
            if numeric[i]:
                try:
                    float(s)
                except ValueError:
                    numeric[i] = False
            if not s.isascii():
                glyphs.update(s)
            if widths[i] < 210:
                widths[i] = min(210, max(widths[i], width(s) + 12))
    unsupported = [
        c
        for c in glyphs
        if ord(c) > 32 and ord(c) not in pdfmetrics.getFont(face).face.charWidths
    ]
    if unsupported:
        raise ValueError((key, unsupported))
    W = max(620, round(sum(widths) + 98), int(width(title) * 13 / size) + 60)
    extra = (W - 98 - sum(widths)) / len(labels)
    widths = [v + extra for v in widths]

    def lines(row):
        return [wrap(x, w - 9) for x, w in zip(row, widths)]

    headers = lines(labels)
    ht = 11 * max(map(len, headers)) + 13
    notes = wrap(note, W - 65) if note else []
    y0 = 58 + ht + 12 * len(notes)
    pages = []
    batch = []
    y = y0
    for ix, row in rows:
        fields = lines(row)
        height = 11 * max(map(len, fields)) + 3
        if batch and y + height > 1550:
            pages.append((batch, y))
            batch = []
            y = y0
        batch.append((ix, y, height, fields))
        y += height
    pages.append((batch, y))
    return title, labels, headers, ht, notes, widths, numeric, pages, W, y0


def render(path):
    key = path.stem
    rows = [json.loads(line) for line in path.open()]
    title, labels, headers, ht, notes, widths, numeric, pages, W, y0 = layout(rows, key)
    folder = dest / key
    folder.mkdir(parents=True, exist_ok=True)
    file = folder / (key + ".pdf")
    pdf = Canvas(str(file), pageCompression=1, invariant=1)
    pdf.setTitle(title)
    H = max(z for _, z in pages) + 38
    assert H < 14000 and W < 14000
    exported = 0
    for p, (batch, end) in enumerate(pages, 1):
        pdf.setPageSize((W, H))
        pdf.setFillGray(0.12)
        pdf.setFont(face, 13)
        assert width(title) * 13 / size < W - 56, (key, title, W)
        pdf.drawString(28, H - 28, title)
        pdf.setFont(face, size)
        for i, t in enumerate(notes):
            pdf.drawString(28, H - 46 - 12 * i, t)
        pdf.setFillGray(0.88)
        pdf.rect(26, H - y0, W - 52, ht, fill=1, stroke=0)
        pdf.setFillGray(0.965)
        for j, (_, y, h, _) in enumerate(batch):
            if j % 2:
                pdf.rect(26, H - y - h, W - 52, h, stroke=0, fill=1)
        pdf.setStrokeGray(0.38)
        pdf.setLineWidth(0.48)
        for y in (y0 - ht, y0, end):
            pdf.line(26, H - y, W - 26, H - y)
        obj = pdf.beginText()
        obj.setFont(face, size)
        obj.setFillGray(0.1)

        def write(x, y, s):
            obj.setTextOrigin(x, H - y)
            obj.textOut(s)

        def cells(y, fields, head=False):
            x = 70
            for i, parts in enumerate(fields):
                for j, s in enumerate(parts):
                    if s:
                        right = numeric[i] and not head
                        write(
                            x + widths[i] - 5 - width(s) if right else x + 4,
                            y + j * 11,
                            s,
                        )
                x += widths[i]

        write(31, y0 - ht + 14, "Row")
        cells(y0 - ht + 14, headers, True)
        for ix, y, h, parts in batch:
            write(31, y + 10.5, str(ix))
            cells(y + 10.5, parts)
            exported += 1
        pdf.drawText(obj)
        pdf.setFillGray(0.32)
        pdf.drawString(
            28,
            H - end - 19,
            "Worksheet rows %s–%s    |    Values shown to eight significant digits where needed. Full precision in the workbook."
            % (batch[0][0], batch[-1][0]),
        )
        pdf.drawRightString(W - 28, H - end - 19, "%s    /    %s" % (p, len(pages)))
        pdf.showPage()
    pdf.save()
    assert len(rows) == exported
    with fitz.open(file) as check:
        assert len(check) == len(pages)
        for page, (batch, end) in zip(check, pages):
            text = page.get_text()
            assert (
                str(batch[0][0]) in text
                and str(batch[-1][0]) in text
                and title[:15] in text
            )
    print(key, exported, len(pages), W, H, sep="\t", flush=True)
    return key, exported, len(pages), W, H


def png(job):
    key, start, stop = job
    with fitz.open(dest / key / (key + ".pdf")) as pdf:
        for index in range(start, stop):
            p = pdf[index]
            scale = 2
            pix = p.get_pixmap(matrix=fitz.Matrix(scale, scale), colorspace=fitz.csGRAY)
            im = Image.frombytes("L", (pix.width, pix.height), pix.samples)
            out = dest / key / ("%s-%04d.png" % (key, index + 1))
            im.save(out, compress_level=2, dpi=(144, 144))
            with Image.open(out) as loaded:
                loaded.verify()
    return stop - start


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("rows", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--font", default="DejaVuSans")
    args = parser.parse_args()
    dest = args.output
    dest.mkdir(exist_ok=True, parents=True)
    font = table_font(args.font)
    pdfmetrics.registerFont(TTFont(face, font))
    files = sorted(args.rows.glob("*.jsonl"), key=lambda f: -f.stat().st_size)
    # Share the loaded font metrics in Linux worker processes.
    import multiprocessing as mp

    with concurrent.futures.ProcessPoolExecutor(
        args.jobs, mp_context=mp.get_context("fork")
    ) as pool:
        pages = []
        tasks = []
        results = [pool.submit(render, p) for p in files]
        for res in concurrent.futures.as_completed(results):
            k, n, p, w, h = res.result()
            pages.append((k, n, p, w, h))
            tasks.extend(
                pool.submit(png, (k, i, min(p, i + 12))) for i in range(0, p, 12)
            )
        assert sum(t.result() for t in tasks) == sum(r[2] for r in pages)
        assert len(pages) == len(files) > 0
    (dest / "Pages.tsv").write_text(
        "Table\tData rows\tPages\tWidth (pt)\tHeight (pt)\n"
        + "".join("\t".join(map(str, row)) + "\n" for row in sorted(pages))
    )
