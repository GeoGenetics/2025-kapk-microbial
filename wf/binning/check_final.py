"""Recount 119_50 benchmark bins from the final clusters and verified QC reports."""

from pathlib import Path
from collections import defaultdict
import argparse
import csv
import hashlib


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def emit(path, rows):
    with path.open("x") as out:
        w = csv.DictWriter(out, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def stage(root, directory):
    directory.mkdir()
    manifest = []
    for run in sorted((root / "comebin").glob("14648238_rep*")):
        result = run / "bins/comebin_res"
        (winner,) = [
            l.split("Final result:")[-1].strip()
            for l in (result / "comebin.log").read_text().splitlines()
            if "Final result:" in l
        ]
        if "Leiden_" not in winner:
            raise ValueError(f"Unexpected selected map for {run}")

        def partitions(p):
            sets = defaultdict(set)
            for line in p.read_text().splitlines():
                contig, group = line.split("\t")
                sets[group].add(contig)
            return {frozenset(s) for s in sets.values()}

        final = partitions(result / "comebin_res.tsv")
        if not final <= partitions(result / "cluster_res" / Path(winner).name):
            raise ValueError(f"Final solution differs from selected clusters for {run}")
        seen = set()
        for p in sorted((result / "comebin_res_bins").glob("*.fa")):
            data = p.read_bytes()
            headers = [
                s.split()[0][1:].decode()
                for s in data.splitlines()
                if s.startswith(b">")
            ]
            ids = frozenset(headers)
            if len(headers) != len(ids) or ids not in final or ids in seen:
                raise ValueError(f"Unexpected cluster {p}")
            seen.add(ids)
            key = run.name.split("_")[1] + "__" + p.stem
            (directory / (key + ".fa")).symlink_to(p.resolve())
            manifest.append(
                dict(
                    Name=key,
                    run=run.name,
                    contigs=len(ids),
                    bp=sum(len(s) for s in data.splitlines() if not s.startswith(b">")),
                    sha256=hashlib.sha256(data).hexdigest(),
                )
            )
        if seen != final:
            raise ValueError(f"Incomplete output for {run}")
    if len(manifest) != 308:
        raise ValueError("Expected 308 COMEBin FASTAs")
    emit(directory.parent / "final-inputs.tsv", manifest)


def count(root, manifest, quality, out):
    inputs = {r["Name"]: r for r in rows(manifest)}
    reports = defaultdict(list)
    for r in rows(quality):
        item = inputs.pop(r["Name"])
        if (item["contigs"], item["bp"]) != (r["Total_Contigs"], r["Genome_Size"]):
            raise ValueError(r["Name"])
        (model,) = [
            s for s in ["General", "Specific"] if s in r["Completeness_Model_Used"]
        ]
        reports[("comebin", item["run"])].append(
            (float(r["Completeness_" + model]), float(r["Contamination"]))
        )
    if inputs or len(reports) != 5:
        raise ValueError("Incomplete COMEBin results")
    for run in sorted((root / "semibin2_selfsup").glob("14368861_rep*")):
        qc = run / "bins/checkm2"
        if "version 1.1.0" not in (qc / "checkm2.log").read_text().splitlines()[0]:
            raise ValueError(run)
        reports[("semibin2_selfsup", run.name)] = [
            (float(r["Completeness"]), float(r["Contamination"]))
            for r in rows(qc / "quality_report.tsv")
        ]
    if len(reports) != 8:
        raise ValueError("Expected eight runs")
    emit(
        out,
        [
            dict(
                tool=tool,
                run=run,
                bins=len(values),
                passes=sum(c >= 50 and k < 10 for c, k in values),
                upper=sum(c >= 90 and k < 5 for c, k in values),
            )
            for (tool, run), values in sorted(reports.items())
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ablation", type=Path)
    parser.add_argument("--stage", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    if args.stage:
        stage(args.ablation, args.stage)
    if args.report:
        count(args.ablation, Path("final-inputs.tsv"), args.report, Path("counts.tsv"))
