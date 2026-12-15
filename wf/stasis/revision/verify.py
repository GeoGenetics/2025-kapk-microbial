"""Recompute the four age comparisons from the BEAST 2 logs using Python 3.9+."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import statistics
import xml.etree.ElementTree as ET

ALIGNMENT = "7daaa7489385329dfd0a0caf311624e75a52ab761761591a483d9eee62b27e0f"
TOPOLOGY = "20004ec517002dda0304fb65d8a12d0c814b1c1b1437ee924774314ad6816593"


def require(condition, error):
    if not condition:
        raise ValueError(error)


def records(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def digest(path):
    with path.open("rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def hpd(values):
    """Shortest interval with the same sample spacing as coda HPDinterval."""
    v = sorted(values)
    span = round(0.95 * len(v))
    i = min(range(len(v) - span), key=lambda k: v[k + span] - v[k])
    return statistics.median(v), v[i], v[i + span]


def check_files(base):
    manifest = records(base / "files.tsv")
    expected = {entry["file"] for entry in manifest}
    actual = {f.relative_to(base).as_posix() for f in base.rglob("*")
              if f.is_file() and f != base / "files.tsv"}
    require(len(manifest) == len(expected) and expected == actual, "File set differs")
    for entry in manifest:
        f = base / entry["file"]
        require(digest(f) == entry["sha256"], f"Checksum mismatch {f}")
    inputs = base / "inputs"
    require(digest(inputs / "Uboth.fa") == ALIGNMENT, "Alignment mismatch")
    require(digest(inputs / "Uboth.treefile") == TOPOLOGY, "Topology mismatch")
    seq = {}
    for part in (inputs / "Uboth.fa").read_text().split(">")[1:]:
        key, *lines = part.split()
        seq[key] = "".join(lines)
    require(len(seq) == 20 and {len(v) for v in seq.values()} == {293676}, "Matrix size")
    cols = list(map(int, (inputs / "columns.txt").read_text().split()))
    mask = [int(x["column1"]) for x in records(inputs / "masks.tsv") if x["marked"] == "1"]
    require(cols == mask and len(cols) == 293676, "Read support mask")
    marks = [i for i, a, b in zip(cols, seq["original"], seq["long_unmerged"]) if a != b]
    expected_marks = sorted(int(r["col"]) for r in records(base / "fragments/coords.tsv"))
    require(len(marks) == 318 and marks == expected_marks, "Marker coordinates")
    genomes = records(base / "genomes/hashes.tsv")
    require(len(genomes) == 16, "Genome count")
    for x in genomes:
        require(digest(base / "genomes" / x["file"]) == x["sha256"], x["file"])
    return seq


def chain(root, row, seq, fixed, cap):
    folder = root / "clock" / row["case"]
    xml = folder / "model.xml"
    require(digest(xml) == row["xml_sha"], xml)
    cfg = ET.parse(xml)
    observed = {x.get("taxon"): x.get("value") for x in cfg.findall("data/sequence")}
    require(seq == observed, folder)
    prior = row["mode"] == "prior"
    run = cfg.find("run")
    require(run.get("sampleFromPrior") == str(prior).lower(), folder)
    for tag in ("Long", "Original"):
        node = cfg.find(f".//*[@id='{tag}Date']/Uniform")
        if fixed and tag == "Original":
            dates = dict(pair.split("=") for pair in cfg.find(".//trait").text.split(","))
            require(node is None and int(dates["original"]) == 1920000, folder)
        else:
            require(node is not None and float(node.get("lower")) == 0
                    and float(node.get("upper")) == cap, folder)
    steps, stride = int(row["steps"]), int(row["log_every"])
    require(int(run.get("chainLength")) == steps, folder)
    with (folder / "trace.log").open() as handle:
        reader = csv.DictReader((s for s in handle if not s.startswith("#")), delimiter="\t")
        require(("height(original)" in reader.fieldnames) != fixed, folder)
        require(("rateOriginal" in reader.fieldnames) == (row["clock"] == "OL"), folder)
        count = 0
        for state in reader:
            t = int(state["Sample"])
            require(t == stride * count, folder)
            count += 1
            if 5 * t <= steps:
                continue
            o = 1920000 if fixed else float(state["height(original)"])
            u = float(state["height(long_unmerged)"])
            require(0 <= o <= cap and 0 <= u <= cap, folder)
            yield o / 1e6, u / 1e6
        require(count == steps // stride + 1, folder)


def compare(base, seq, fixed):
    name, series = ("fixed", "both20") if fixed else ("free", "free20")
    root = base / "clocks" / name
    m = records(root / f"models-{series}.tsv")
    require(len(m) == len({row["seed"] for row in m}) == 32, name)
    field = "clock" if fixed else "mask"
    expected = records(root / "Summary.tsv")
    for fit in (("L", "OL") if fixed else ("F27", "F54")):
        ref, = [v for v in expected if v["clock" if fixed else "fit"] == fit]
        require(ref["passed"] == "True", f"Check convergence for {fit}")
        probs = []
        for mode in ("prior", "data"):
            cases = [v for v in m if v[field] == fit and v["mode"] == mode]
            require(len(cases) == 8 and {int(v["start"]) for v in cases} == set(range(8)), fit)
            draws = []
            for v in cases:
                require(v["alignment_sha"] == ALIGNMENT and v["tree_sha"] == TOPOLOGY, fit)
                draws.extend(chain(root, v, seq, fixed, 5400000 if fit == "F54" else 2700000))
            p = sum(u < o for o, u in draws) / len(draws)
            key = "prior_younger" if mode == "prior" else "posterior_younger"
            require(math.isclose(float(ref[key]), p, abs_tol=1e-10), key)
            probs.append(p)
        original, unmerged = zip(*draws)
        gap = [o - u for o, u in draws]
        labels = (("median_Ma HPD_low HPD_high", "median_gap_Ma gap_low gap_high") if fixed
                  else ("U_median_Ma U_low U_high", "gap_Ma gap_low gap_high", "O_median_Ma O_low O_high"))
        for keys, values in zip(labels, (unmerged, gap, original)):
            for k, result in zip(keys.split(), hpd(values)):
                require(math.isclose(result, float(ref[k]), abs_tol=1e-8), f"{fit} {k}")
        print(fit, *(f"{v:.5f}" for v in (statistics.median(original), statistics.median(unmerged),
                                           statistics.median(gap), *probs)), sep="\t")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="Extracted evidence directory containing files.tsv")
    base = parser.parse_args().data
    seq = check_files(base)
    print("fit", "O_Ma", "U_Ma", "paired_gap_Ma", "prior_U_younger", "posterior_U_younger", sep="\t")
    for fixed in (True, False):
        compare(base, seq, fixed)


if __name__ == "__main__":
    main()
