"""Audit 119_50 comparator bins and report quality, taxonomy and shared sequence."""

import argparse
import csv
import gzip
import hashlib
from pathlib import Path


def table(path, key="Name"):
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    data = {row[key]: row for row in rows}
    if not data or len(data) != len(rows):
        raise ValueError(f"Missing or repeated identifiers in {path}")
    return data


def write(path, rows):
    with path.open("w") as handle:
        out = csv.DictWriter(handle, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def sequences(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt") as handle:
        name, seq = None, []
        for line in handle:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq).upper()
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
        if name:
            yield name, "".join(seq).upper()


def stage(args):
    assembly = {k: v for k, v in sequences(args.assembly) if len(v) >= 1001}
    rates = table(args.amber / "smiley_plot_rates.tsv", "contig")
    reference = dict(sequences(args.amber / "bin_32.fa"))
    if len(assembly) != 28162 or assembly.keys() != rates.keys():
        raise ValueError("Assembly and AMBER contig sets differ")
    if len(reference) != 381 or any(assembly[k] != v for k, v in reference.items()):
        raise ValueError("Unexpected bin_32 reference")
    ct = min(float(rates[k]["ct_5p_0"]) for k in reference)
    ga = min(float(rates[k]["ga_3p_0"]) for k in reference)
    low = {k for k, r in rates.items() if float(r["ct_5p_0"]) < ct and float(r["ga_3p_0"]) < ga}
    target = args.output / "genomes"
    target.mkdir(parents=True)
    records = []
    for method, seeds in (("comebin", 5), ("semibin2", 3)):
        for seed in range(1, seeds + 1):
            if method == "semibin2":
                root = args.semi / f"rep{seed}" / "bins"
                with (root / "data.csv").open() as handle:
                    reader = csv.reader(handle)
                    next(reader)
                    ids = [row[0] for row in reader]
                if len(ids) != len(assembly) or set(ids) != assembly.keys():
                    raise ValueError(f"Unexpected input in {root}")
                paths = sorted((root / "output_bins").glob("*.fa*"))
            else:
                paths = sorted(args.comebin.glob(f"rep{seed}__*.fa"))
            if not paths:
                raise ValueError(f"Missing bins for {method} seed {seed}")
            used = set()
            for path in paths:
                name = path.name.split(".fa")[0].split("__")[-1]
                prefix = "corep" if method == "comebin" else "semi"
                identifier = f"{prefix}{seed}__{name}"
                contigs = {}
                for k, v in sequences(path):
                    if k in used or v != assembly.get(k):
                        raise ValueError(f"Repeated or mismatched sequence {k} in {path}")
                    used.add(k)
                    contigs[k] = len(v)
                src = gzip.open if path.suffix == ".gz" else open
                with src(path, "rb") as handle:
                    data = handle.read()
                with (target / (identifier + ".fa")).open("xb") as handle:
                    handle.write(data)
                hits = low.intersection(contigs)
                records.append(dict(Name=identifier, method=method, seed=seed, bin=name,
                                    contigs=len(contigs), bp=sum(contigs.values()),
                                    shared_bp=sum(contigs[k] for k in reference.keys() & contigs.keys()),
                                    low_both=len(hits), low_bp=sum(contigs[k] for k in hits),
                                    sha256=hashlib.sha256(data).hexdigest()))
    write(args.output / "inputs.tsv", records)


def assess(args):
    bins = table(args.output / "inputs.tsv")
    quality = table(args.semibin_qc)
    for name, row in table(args.comebin_qc).items():
        key = "co" + name
        if key in quality:
            raise ValueError(f"Duplicate identifier {key}")
        quality[key] = row
    if bins.keys() != quality.keys():
        raise ValueError("CheckM2 and FASTA identifiers differ")
    eligible = args.output / "eligible"
    eligible.mkdir()
    for name, row in bins.items():
        score = quality[name]
        if (row["bp"], row["contigs"]) != (score["Genome_Size"], score["Total_Contigs"]):
            raise ValueError(f"CheckM2 dimensions differ for {name}")
        model, = [m for m in ("General", "Specific") if m in score["Completeness_Model_Used"]]
        comp = float(score["Completeness_" + model])
        cont = float(score["Contamination"])
        passed = comp >= 50 and cont < 10
        row.update(model=model, completeness=comp, contamination=cont,
                   passes=int(passed), upper=int(comp >= 90 and cont < 5))
        if passed:
            path = args.output / "genomes" / (name + ".fa")
            if hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
                raise ValueError(f"FASTA changed for {name}")
            (eligible / path.name).symlink_to(path.resolve())
    write(args.output / "quality.tsv", list(bins.values()))


def summarize(args):
    bins = list(table(args.output / "quality.tsv").values())
    totals, matches = [], []
    for method, seeds in (("comebin", 5), ("semibin2", 3)):
        for seed in range(1, seeds + 1):
            rows = [r for r in bins if (r["method"], r["seed"]) == (method, str(seed))]
            rows.sort(key=lambda r: -int(r["shared_bp"]))
            if len(rows) < 2 or rows[0]["shared_bp"] == rows[1]["shared_bp"]:
                raise ValueError(f"Missing or ambiguous match for {method} {seed}")
            totals.append(dict(method=method, seed=seed, min_bp=1001, bins=len(rows),
                               passes=sum(int(r["passes"]) for r in rows),
                               upper=sum(int(r["upper"]) for r in rows)))
            matches.append(rows[0])
    if sum(t["bins"] for t in totals) != len(bins):
        raise ValueError("Unexpected method or seed")
    write(args.output / "benchmark.tsv", totals)
    write(args.output / "119_50-overlap.tsv", matches)


def report(args):
    bins = list(table(args.output / "quality.tsv").values())
    eligible = {r["Name"] for r in bins if r["passes"] == "1"}
    gunc = table(args.gunc, "genome")
    tax = {}
    for path in sorted(args.gtdb.glob("gtdbtk.*.summary.tsv")):
        for name, row in table(path, "user_genome").items():
            if name in tax:
                raise ValueError(f"Repeated GTDB-Tk identifier {name}")
            tax[name] = row["classification"]
    for path in (args.gtdb / "align").glob("gtdbtk.*.filtered.tsv"):
        for line in path.read_text().splitlines():
            name, reason = line.split("\t", 1)
            tax.setdefault(name, "Unclassified (" + reason + ")")
    if eligible != tax.keys() or eligible != gunc.keys():
        raise ValueError("Classification results do not cover the eligible set")
    summary = []
    for method, seed in sorted({(x["method"], x["seed"]) for x in bins}):
        rows = [x for x in bins if x["method"] == method and x["seed"] == seed]
        rows.sort(key=lambda x: -int(x["shared_bp"]))
        if len(rows) < 2 or rows[0]["shared_bp"] == rows[1]["shared_bp"]:
            raise ValueError(f"Ambiguous match in {method} seed {seed}")
        for row in rows:
            name = row["Name"]
            row.update(taxonomy=tax.get(name, ""), GUNC=gunc.get(name, {}).get("pass.GUNC", ""),
                       closest=int(row is rows[0]))
        summary.append(dict(method=method, seed=seed, total=len(rows),
                            passes=sum(int(r["passes"]) for r in rows),
                            upper=sum(int(r["upper"]) for r in rows),
                            pass_GUNC=sum(r["GUNC"] == "True" for r in rows),
                            Bog38=",".join(r["bin"] for r in rows if "g__Bog-38" in r["taxonomy"].split(";")),
                            closest=rows[0]["bin"], shared_bp=rows[0]["shared_bp"],
                            low_both=rows[0]["low_both"]))
    write(args.output / "classified.tsv", bins)
    write(args.output / "summary.tsv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    commands = parser.add_subparsers(required=True)
    for action, opts in ((stage, ("assembly", "amber", "semi", "comebin")),
                         (assess, ("semibin_qc", "comebin_qc")), (summarize, ()), (report, ("gtdb", "gunc"))):
        command = commands.add_parser(action.__name__)
        command.set_defaults(action=action)
        for option in opts:
            command.add_argument("--" + option, type=Path, required=True)
    args = parser.parse_args()
    args.action(args)
