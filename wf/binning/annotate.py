"""Combine the two verified quality tables with new classifications by full FASTA ID."""

import argparse
import csv
from pathlib import Path
from catalogue import table, require_set


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("quality", type=Path)
    parser.add_argument("checkm", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--taxonomy", type=Path, help="Directory with gtdbtk and gunc subdirectories"
    )
    parser.add_argument(
        "--stage", type=Path, help="New directory for eligible bin symlinks"
    )
    parser.add_argument("--genomes", type=Path)
    args = parser.parse_args()
    base = table(args.quality, "Name")
    check = table(args.checkm, "Name")
    manifest = table(Path(__file__).with_name("bins.tsv"), "Name")
    for data in [base, check]:
        require_set(data, manifest, "bin names")
    if bool(args.stage) != bool(args.genomes):
        parser.error("--stage and --genomes must be used together")
    selected = {k for k, r in base.items() if r["meets_50_10"] == "1"}
    if args.stage:
        import hashlib

        args.stage.mkdir()
        for name in sorted(selected):
            p = args.genomes / (name + ".fa")
            if hashlib.sha256(p.read_bytes()).hexdigest() != manifest[name]["sha256"]:
                raise ValueError(f"{name} has unexpected sequence content")
            (args.stage / p.name).symlink_to(p.resolve())
    tax, gunc, filtered = {}, {}, {}
    if args.taxonomy:
        for path in sorted((args.taxonomy / "gtdbtk").glob("gtdbtk.*.summary.tsv")):
            data = table(path, "user_genome")
            if set(data).intersection(tax):
                raise ValueError("Duplicate GTDB identifiers")
            tax.update(data)
        for path in sorted(
            (args.taxonomy / "gtdbtk" / "align").glob("gtdbtk.*.filtered.tsv")
        ):
            for line in path.read_text().splitlines():
                name, reason = line.split("\t", 1)
                if name in filtered or name not in selected:
                    raise ValueError(f"Unexpected filtered genome {name}")
                filtered[name] = reason
                if name not in tax:
                    tax[name] = {"classification": "Unclassified"}
        (gpath,) = (args.taxonomy / "gunc").glob("GUNC.*maxCSS_level.tsv")
        gunc = table(gpath, "genome")
        require_set(tax, selected, "GTDB-Tk")
        require_set(gunc, selected, "GUNC")
    rows = []
    for name, r in base.items():
        q = check[name]
        if (
            r["sha256"] != manifest[name]["sha256"]
            or r["bp"] != q["Genome_Size"]
            or r["contigs"] != q["Total_Contigs"]
        ):
            raise ValueError(f"Bin mismatch for {name}")
        g = gunc.get(name, {})
        rows.append(
            {
                **r,
                "n50": q["Contig_N50"],
                "longest": q["Max_Contig_Length"],
                "coding_density": q["Coding_Density"],
                "cds": q["Total_Coding_Sequences"],
                "taxonomy": tax.get(name, {}).get("classification", ""),
                "gtdb_filter": filtered.get(name, ""),
                "gunc_pass": g.get("pass.GUNC", ""),
                "gunc_level": g.get("taxonomic_level", ""),
                "gunc_css": g.get("clade_separation_score", ""),
                "gunc_contamination_portion": g.get("contamination_portion", ""),
                "gunc_reference_rep_score": g.get("reference_representation_score", ""),
            }
        )
    with args.output.open("x") as handle:
        fields = [k for k in rows[0] if k != "sha256"] + ["sha256"]
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
