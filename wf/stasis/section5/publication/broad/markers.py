"""Rebuild the broad protein alignment from genomes, excluding ambiguous copies."""

import argparse, csv, hashlib, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict, Counter
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def rows(path):
    records = list(SeqIO.parse(path, "fasta"))
    seq = {r.id: str(r.seq).upper().rstrip("*") for r in records}
    assert len(records) == len(seq) > 0, path
    return seq


def save(path, data):
    SeqIO.write(
        [SeqRecord(Seq(s), id=k, description="") for k, s in data.items()],
        path,
        "fasta",
    )


def run(cmd, log, stdout=None):
    with open(log, "ab") as stream:
        subprocess.run(
            cmd, check=True, stdout=stream if stdout is None else stdout, stderr=stream
        )


def predict(r):
    tag = r["tip"]
    gen = source / "genomes" / (tag + ".fna")
    assert hashlib.sha256(gen.read_bytes()).hexdigest() == r["sha256"]
    faa = out / (tag + ".faa")
    tbl = out / (tag + ".tbl")
    log = out / (tag + ".log")
    run(
        [
            "prodigal",
            "-i",
            gen,
            "-a",
            faa,
            "-p",
            "meta",
            "-g",
            "11",
            "-q",
            "-f",
            "gff",
            "-o",
            out / (tag + ".gff"),
        ],
        log,
    )
    run(
        [
            "hmmsearch",
            "--cpu",
            "1",
            "-E",
            "1e-10",
            "--noali",
            "--tblout",
            tbl,
            "-o",
            out / (tag + ".hmmout"),
            out / "profiles.hmm",
            faa,
        ],
        log,
    )
    assert "# [ok]" in tbl.read_text()[-200:], tbl
    proteins = rows(faa)
    hits = defaultdict(set)
    for line in tbl.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split()
        assert fields[2] in markers and float(fields[4]) <= 1e-10
        hits[fields[2]].add(fields[0])
    counts = Counter(p for s in hits.values() for p in s)
    calls = {}
    for m in markers:
        ids = sorted(hits[m])
        state = (
            "absent"
            if not ids
            else "multiple"
            if len(ids) > 1
            else "cross_hit"
            if counts[ids[0]] > 1
            else "single"
        )
        calls[m] = (state, ",".join(ids), proteins[ids[0]] if state == "single" else "")
    return calls


def align(m):
    fasta = out / (m + ".faa")
    seq = {t: records[t][m][2] for t in tags if records[t][m][2]}
    assert len(seq) >= 4, m
    save(fasta, seq)
    aln = out / (m + ".aln")
    with aln.open("wb") as f:
        run(
            [
                "mafft",
                "--thread",
                "1",
                "--localpair",
                "--maxiterate",
                "1000",
                "--quiet",
                fasta,
            ],
            out / (m + ".log"),
            f,
        )
    msa = rows(aln)
    assert set(seq) == set(msa) and len({len(v) for v in msa.values()}) == 1
    assert all(v.replace("-", "") == seq[t] for t, v in msa.items())
    return msa


ap = argparse.ArgumentParser()
ap.add_argument("source", type=Path)
ap.add_argument("output", type=Path)
ap.add_argument("--jobs", type=int, default=8)
ap.add_argument(
    "--bin32-only",
    action="store_true",
    help="Exclude bin_93 before prediction and alignment",
)
args = ap.parse_args()
source = args.source.resolve()
out = args.output.resolve()
out.mkdir(parents=True, exist_ok=False)
panel = list(csv.DictReader((source / "panel.tsv").open(), delimiter="\t"))
tags = [r["tip"] for r in panel]
assert len(tags) == len(set(tags)) == len({r["sha256"] for r in panel}) == 93
if args.bin32_only:
    panel = [r for r in panel if r["tip"] != "bin_93"]
    tags = [r["tip"] for r in panel]
    assert len(tags) == 92 and "bin_32" in tags
    with (out / "panel.tsv").open("w") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(panel[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(panel)
markers = sorted(p.stem for p in (source / "markers").glob("*.hmm"))
assert len(markers) == 38
# The archived profiles mix HMMER3/b and 3/f records. Convert individually.
with (out / "profiles.hmm").open("wb") as stream:
    for m in markers:
        run(
            ["hmmconvert", source / "markers" / (m + ".hmm")],
            out / "profiles.log",
            stream,
        )
with (out / "profiles.tsv").open("w") as stream:
    run(["hmmstat", out / "profiles.hmm"], out / "profiles.log", stream)
found = [
    r.split()[1]
    for r in (out / "profiles.tsv").read_text().splitlines()
    if r and not r.startswith("#")
]
assert found == markers, found
with ThreadPoolExecutor(args.jobs) as pool:
    records = dict(zip(tags, pool.map(predict, panel)))
    with open(out / "marker-hits.tsv", "w") as f:
        print("tip", "marker", "status", "protein", "aa", sep="\t", file=f)
        for t in tags:
            for m, (state, p, seq) in records[t].items():
                print(t, m, state, p, len(seq), file=f, sep="\t")
    print(
        "Single-copy markers:",
        [
            (r["tip"], sum(v[0] == "single" for v in records[r["tip"]].values()))
            for r in panel
            if r["source"] == "current"
        ],
        flush=True,
    )
    with open(out / "marker-occupancy.tsv", "w") as f:
        print("marker", "unambiguous", "total", "retained", sep="\t", file=f)
        selected = []
        for m in markers:
            n = sum(bool(records[t][m][2]) for t in tags)
            keep = n * 2 >= len(tags)
            print(m, n, len(tags), int(keep), sep="\t", file=f)
            if keep:
                selected.append(m)
    print(
        "Retained",
        len(selected),
        "of",
        len(markers),
        "markers at >=50% single-copy occupancy",
        flush=True,
    )
    data = dict(zip(selected, pool.map(align, selected)))
concat = {t: "" for t in tags}
with open(out / "blocks.tsv", "w") as f:
    print("marker", "start", "end", "tips", file=f, sep="\t")
    for m, msa in data.items():
        w = len(next(iter(msa.values())))
        offset = len(concat[tags[0]])
        for t in tags:
            concat[t] += msa.get(t, "-" * w)
        print(m, offset + 1, offset + w, len(msa), file=f, sep="\t")
save(out / "concat.faa", concat)
run(
    [
        "bmge",
        "-i",
        out / "concat.faa",
        "-t",
        "AA",
        "-m",
        "BLOSUM30",
        "-of",
        out / "trimmed.faa",
    ],
    out / "bmge.log",
)
trim = rows(out / "trimmed.faa")
assert set(trim) == set(tags) and len({len(s) for s in trim.values()}) == 1
with open(out / "coverage.tsv", "w") as f:
    print(
        "tip",
        "single",
        "multiple",
        "cross_hit",
        "absent",
        "called_aa",
        "total_aa",
        "fraction",
        sep="\t",
        file=f,
    )
    for t in tags:
        c = Counter(x[0] for x in records[t].values())
        n = sum(x in "ARNDCQEGHILKMFPSTWYV" for x in trim[t])
        print(
            t,
            c["single"],
            c["multiple"],
            c["cross_hit"],
            c["absent"],
            n,
            len(trim[t]),
            n / len(trim[t]),
            sep="\t",
            file=f,
        )
        assert n > 0, t
print("Trimmed", len(trim), len(trim["bin_32"]), flush=True)
