"""Write the figure proof and model-specific evidence. Never change genome calls."""

import argparse, shutil
from pathlib import Path
import fitz
import pandas as pd


def read(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


pa = argparse.ArgumentParser()
pa.add_argument("run", type=Path)
pa.add_argument("output", type=Path)
args = pa.parse_args()
o = args.output
o.mkdir(exist_ok=True, parents=True)
for note in ("Legend.md", "Model-notes.md"):
    shutil.copyfile(Path(__file__).parent / "structure" / note, o / note)
q = args.run / "plot"
s = args.run / "structure"
summary = read(s / "audit/models.tsv")
assert len(summary) == 33
hi = read(q / "Highlights.tsv")
assert len(hi) == 62
data = []
for mod in ["Mtr8", "TyrRS", "MCM"]:
    tab = read(s / "audit" / f"{mod}-consensus.tsv")
    sel = tab[tab.variable].copy()
    assert set(zip(sel.group, sel.pos)) == set(
        zip(hi[hi.model == mod].protein, hi[hi.model == mod].pos)
    )
    assert (
        sel.comparable.all()
        and (sel.aa == sel.model_aa).all()
        and (sel.aa != "X").all()
    )
    sel["confidence_note"] = ["below 70" if p < 70 else "" for p in sel.pLDDT]
    (record,) = summary[
        (summary.model == mod)
        & (summary.source == "consensus")
        & (summary["rank"] == 1)
    ].itertuples()
    assert set(hi[hi.model == mod].sha256) == {record.sha256}
    shutil.copyfile(s / "predictions" / record.pdb, o / f"bin32-{mod}.pdb")
    data.append(sel)
    shutil.copyfile(s / "audit" / f"{mod}-consensus.tsv", o / f"{mod}-residues.tsv")
pd.concat(data).to_csv(o / "Highlighted-residues.tsv", sep="\t", index=False)
for f in [
    "audit/geometry.tsv",
    "audit/models.tsv",
    "codon-resolution.tsv",
    "matched.tsv",
    "queries.json",
]:
    shutil.copyfile(s / f, o / Path(f).name)
for f in [
    "Figure-7.pdf",
    "Figure-7.svg",
    "Tree-order.tsv",
    "Tree-identity.tsv",
    "Leaders.tsv",
    "Highlights.tsv",
    "Figure-sites.tsv",
]:
    shutil.copyfile(q / f, o / f)
with fitz.open(q / "Figure-7.pdf") as doc:
    page = doc[0]
    txt = page.get_text()
    assert not any(
        t in txt for t in ("bin_32 consensus model", "TyrRS (bin_32)", "MCM (bin_32)")
    )
    assert all(
        x in txt
        for x in [
            "Mch",
            "aIF1A",
            "MCM",
            "99.17%",
            "328,837",
            "TyrRS",
            "Mtr complex",
            "21 / 331",
            "4 / 664",
            "37 / 1,421",
        ]
    )
    page.get_pixmap(dpi=600).save(o / "Figure-7.png")
    page.get_pixmap(dpi=200).save(o / "Preview.png")
for f in ["Section5-full-tree.pdf", "Mtr-gene-order.pdf", "../toolik/Toolik.pdf"]:
    shutil.copyfile(q / f, o / Path(f).name)
print("62 highlighted positions matched the archived comparison and model residues.")
