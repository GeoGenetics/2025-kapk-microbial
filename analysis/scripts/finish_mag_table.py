"""Repair openxlsx's single-cell extent and unused worksheet relationships in S19."""

import os
import posixpath
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

path = Path(sys.argv[1])
last_cell = sys.argv[2]
tmp = path.with_suffix(".building.xlsx")
with zipfile.ZipFile(path) as src, zipfile.ZipFile(tmp, "w") as dst:
    sheet = src.read("xl/worksheets/sheet1.xml")
    if last_cell.encode() not in sheet:
        raise ValueError("Missing last cell in MAG table")
    for item in src.infolist():
        data = src.read(item)
        if item.filename == "xl/worksheets/sheet1.xml":
            data = data.replace(
                b'<dimension ref="A1"/>', f'<dimension ref="A1:{last_cell}"/>'.encode()
            )
        elif item.filename == "xl/worksheets/_rels/sheet1.xml.rels":
            rels = ET.fromstring(data)
            for rel in list(rels):
                target = posixpath.normpath("xl/worksheets/" + rel.attrib["Target"])
                if target not in src.namelist():
                    if f'r:id="{rel.attrib["Id"]}"'.encode() in sheet:
                        raise ValueError(f"Unresolved sheet reference to {target}")
                    rels.remove(rel)
            data = ET.tostring(rels, encoding="utf-8", xml_declaration=True)
        dst.writestr(item, data)
os.replace(tmp, path)
