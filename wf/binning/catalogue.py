"""Verify the two archived AMBER partitions and join their CheckM2 results."""

import argparse
import csv
import hashlib
from pathlib import Path


def table(path, key):
    rows = {}
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            name = row[key]
            if name in rows:
                raise ValueError(f"{path} contains duplicate {name}")
            rows[name] = row
    return rows


def require_set(observed, expected, label):
    if set(observed) != set(expected):
        missing = sorted(set(expected) - set(observed))
        extra = sorted(set(observed) - set(expected))
        raise ValueError(f"{label} missing {missing[:5]}, unexpected {extra[:5]}")


def verify(sources, manifest):
    verified = {}
    for group, directory in sources.items():
        stats = table(directory / "bin_stats.tsv", "bin")
        damage = table(directory / "damage_per_bin.tsv", "bin")
        expected = {r["bin"] for r in manifest.values() if r["collection"] == group}
        require_set(stats, expected, directory)
        require_set((p.stem for p in directory.glob("bin_*.fa")), expected, directory)
        require_set(damage, expected, directory / "damage_per_bin.tsv")
        for bin_id in sorted(expected, key=lambda b: int(b.split("_")[1])):
            name = f"{group}__{bin_id}"
            source = directory / f"{bin_id}.fa"
            record = manifest[name]
            with source.open("rb") as handle:
                digest = hashlib.file_digest(handle, "sha256").hexdigest()
            if digest != record["sha256"]:
                raise ValueError(f"Unexpected sequence file for {name}")
            s = stats[bin_id]
            if (s["contigs"], s["total_bp"]) != (record["contigs"], record["bp"]):
                raise ValueError(f"Unexpected AMBER statistics for {name}")
            verified[name] = (source, s, damage[bin_id])
    require_set(verified, manifest, "AMBER inputs")
    return verified


def combine(manifest, verified, report):
    quality = table(report, "Name")
    require_set(quality, manifest, report)
    results = []
    for name, (_, stats, damage) in verified.items():
        q = quality[name]
        r = manifest[name]
        if (q["Total_Contigs"], q["Genome_Size"]) != (r["contigs"], r["bp"]):
            raise ValueError(f"Unexpected CheckM2 dimensions for {name}")
        model = q["Completeness_Model_Used"]
        models = [m for m in ("General", "Specific") if m in model]
        if len(models) != 1:
            raise ValueError(f"Unknown completeness model for {name} ({model})")
        comp = float(q["Completeness_" + models[0]])
        cont = float(q["Contamination"])
        results.append(
            {
                **r,
                "completeness": comp,
                "contamination": cont,
                "model": model,
                "general": q["Completeness_General"],
                "specific": q["Completeness_Specific"],
                "meets_50_10": int(comp >= 50 and cont < 10),
                "meets_90_5": int(comp >= 90 and cont < 5),
                "mean_coverage": stats["mean_coverage"],
                "gc_fraction": stats["mean_gc"],
                **{
                    "AMBER_" + k: damage[k]
                    for k in (
                        "amplitude_5p",
                        "amplitude_3p",
                        "ct_1p",
                        "ga_1p",
                        "damage_class",
                    )
                },
            }
        )
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", required=True, type=Path)
    parser.add_argument("--long-unmerged", required=True, type=Path)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument(
        "--stage", type=Path, help="New directory for CheckM2 input links"
    )
    action.add_argument(
        "--report", type=Path, help="CheckM2 --allmodels quality_report.tsv"
    )
    parser.add_argument("--output", type=Path, help="New catalogue TSV for --report")
    args = parser.parse_args()
    if bool(args.report) != bool(args.output):
        parser.error("--report and --output must be used together")
    manifest = table(Path(__file__).with_name("bins.tsv"), "Name")
    verified = verify(
        {"119_50": args.original, "long_unmerged": args.long_unmerged}, manifest
    )
    if args.stage:
        args.stage.mkdir()
        for name, (source, _, _) in verified.items():
            (args.stage / f"{name}.fa").symlink_to(source.resolve())
    else:
        results = combine(manifest, verified, args.report)
        with args.output.open("x") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=results[0], delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(results)


if __name__ == "__main__":
    main()
