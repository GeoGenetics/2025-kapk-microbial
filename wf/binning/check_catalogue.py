"""Cross-check all published bins against the FASTA manifest and the CheckM2 batch."""

import argparse
from pathlib import Path
from catalogue import table, require_set


def check(source, book=None):
    root = Path(__file__).parent
    inputs = table(root / "bins.tsv", "Name")
    estimates = table(root / "checkm2.tsv", "Name")
    results = table(source, "Name")
    require_set(results, inputs, "catalogue")
    require_set(estimates, inputs, "CheckM2")
    records = {}
    if book:
        from openpyxl import load_workbook

        sheet = load_workbook(book, read_only=True).active
        sheet.reset_dimensions()
        rows = list(sheet.values)[3:]
        records = {r[0] + "__" + r[1]: r for r in rows}
        require_set(records, inputs, "S19")
        if len(records) != len(rows):
            raise ValueError("Duplicate S19 rows")
    total = {}
    annotations = any(r["taxonomy"] or r["gunc_pass"] for r in results.values())
    for name, r in results.items():
        q = estimates[name]
        model = q["Completeness_Model_Used"]
        comp = float(
            q["Completeness_General" if "General" in model else "Completeness_Specific"]
        )
        cont = float(q["Contamination"])
        eligible = comp >= 50 and cont < 10
        upper = comp >= 90 and cont < 5
        if not (
            all(r[k] == v for k, v in inputs[name].items())
            and (r["bp"], r["contigs"]) == (q["Genome_Size"], q["Total_Contigs"])
            and (float(r["completeness"]), float(r["contamination"]), r["model"])
            == (comp, cont, model)
            and (int(r["meets_50_10"]), int(r["meets_90_5"])) == (eligible, upper)
        ):
            raise ValueError(name)
        if annotations and (
            bool(r["taxonomy"]) != eligible or bool(r["gunc_pass"]) != eligible
        ):
            raise ValueError(f"Unexpected classification status for {name}")
        if records:
            row = records[name]
            if (
                row[4:9] != (comp, cont, model, int(r["bp"]), int(r["contigs"]))
                or row[-1] != r["sha256"]
                or row[15:20]
                != tuple(
                    float(r["AMBER_" + k])
                    for k in ("ct_1p", "ga_1p", "amplitude_5p", "amplitude_3p")
                )
                + (r["AMBER_damage_class"],)
            ):
                raise ValueError(f"S19 mismatch for {name}")
            if annotations and ((row[22] or ""), (row[23] or "")) != (
                r["taxonomy"],
                r["gunc_pass"],
            ):
                raise ValueError(f"S19 taxonomic mismatch for {name}")
        observed = total.setdefault(r["collection"], [0, 0, 0])
        observed[0] += 1
        observed[1] += eligible
        observed[2] += upper
    if total != {"119_50": [53, 20, 9], "long_unmerged": [132, 64, 32]}:
        raise ValueError(total)
    print(total)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", type=Path)
    parser.add_argument("workbook", type=Path, nargs="?")
    args = parser.parse_args()
    check(args.catalogue, args.workbook)
