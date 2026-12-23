"""Cross-check alignment counts, AMBER calibration and metaDMG fits against the frozen MAGs."""

from pathlib import Path
import csv

import hashlib
import sys
import numpy as np
import pandas as pd
import pysam
import yaml

here = Path(__file__).resolve().parent
run, replay, out = map(Path, sys.argv[1:])
out.mkdir(exist_ok=True, parents=True)


def read(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False)


def save(name, rows):
    df = pd.DataFrame(rows)
    df.to_csv(out / (name + ".tsv"), sep="\t", index=False)
    return df.to_dict("records")


def contigs(path):
    with pysam.FastxFile(str(path)) as f:
        return {r.name: len(r.sequence) for r in f}


qc = read(replay / "figure7/plot/QC.tsv").set_index("tip")
order = read(replay / "expected/Tree-order.tsv").set_index("tip")
quality = read(Path(__file__).resolve().parents[3] / "binning/catalogue.tsv").set_index("Name")
for name, key in [("bin_32", "119_50__bin_32"), ("bin_93", "long_unmerged__bin_93")]:
    for field in ["completeness", "contamination"]:
        order.loc[name, "tree_assembly_" + field] = quality.loc[key, field]
assert len(qc) == 22 and len(order) == 21
targets = {}
genomes = []
for tip in list(order.index) + ["OUT"]:
    q = qc.loc[tip]
    record = dict(
        tip=tip,
        genome=q.genome,
        length=int(q.bp),
        unmasked=int(q.ACGT),
        sha256=q.sha256,
    )
    if tip == "OUT":
        record.update(region="Outgroup", source="Rooting only")
    else:
        t = order.loc[tip]
        fasta = replay / "pangenome/genomes" / (tip + ".fa")
        assert (
            hashlib.sha256(fasta.read_bytes()).hexdigest()
            == t.sequence_sha256
            == q.sha256
        )
        lengths = contigs(fasta)
        assert sum(lengths.values()) == int(q.bp)
        record.update(
            region=t.region,
            contigs=len(lengths),
            completeness=t.tree_assembly_completeness,
            contamination=t.tree_assembly_contamination,
            source={"bin_32": "119_50", "bin_93": "S13, S16, S17 unmerged"}.get(
                tip, "Modern comparison"
            ),
        )
        if tip.startswith("bin_"):
            targets[tip] = lengths
            assert lengths == contigs(run / ("ref" + tip[4:] + ".fa"))
    genomes.append(record)
genomes.append(
    dict(
        tip="bin_93 extended",
        genome="bin_93 + recruited contigs",
        region="Kap København",
        length=1280548,
        contigs=1063,
        source="Quality sensitivity only",
        completeness=order.loc["bin_93"].completeness,
        contamination=order.loc["bin_93"].contamination,
    )
)
save("Genomes", genomes)
models = []
frequencies = []
per_contig = []
for lib in ["119_50", "S13", "S16", "S17"]:
    bin_id = "bin_32" if lib == "119_50" else "bin_93"
    path = run / "auth" / bin_id[4:] / "models"
    raw = dict(
        line.split("\t", 1)
        for line in (path / (lib + ".damage_model.tsv")).read_text().splitlines()
        if "\t" in line
    )
    assert raw["library_type"] == "ds"
    m = dict(genome=bin_id, library=lib)
    for end in ["5p", "3p"]:
        for key in [
            "amplitude_" + end,
            "amplitude_" + end + "_ci_lower",
            "amplitude_" + end + "_ci_upper",
            "lambda_" + end,
            "baseline_" + end,
        ]:
            m[key] = float(raw[key])
    m["classification"] = raw["classification"].split(":")[0]
    models.append(m)
    freq = read(path / (lib + ".interior_damage.tsv"))
    assert len(freq) == 50
    for end in ["5p", "3p"]:
        f = freq[freq.end == end].sort_values("rank")
        assert f["rank"].tolist() == list(range(1, 26))
        for _, r in f.iterrows():
            frequencies.append(
                [bin_id, lib, end, r["rank"], r.mismatches, r.opportunities]
            )
    profile = read(path / (lib + ".damage_profile.tsv"))
    first = profile[profile.position == 1].set_index("contig")
    assert first.index.is_unique and set(first.index) <= set(targets[bin_id])
    counts = {}
    check = {}
    calls = path.parent / "auth" / "libraries" / lib / "level_0" / "calls"
    with (calls / "library_damage_profile.tsv").open() as fh:
        for record in csv.reader(fh, delimiter="\t"):
            if record[0] in ["stats5", "stats3"] and record[1] == "1":
                check[record[0]] = list(map(int, record[2:4]))
            if record[0] == "counts" and record[2] == "1":
                name = bytes.fromhex(record[1]).decode()
                assert name not in counts
                counts[name] = list(map(int, record[3:7]))
    assert set(counts) == set(first.index)
    assert (
        np.sum(list(counts.values()), axis=0).tolist()
        == check["stats5"] + check["stats3"]
    )
    for name, length in targets[bin_id].items():
        row = dict(genome=bin_id, library=lib, contig=name, bp=length)
        if name in counts:
            n5, k5, n3, k3 = counts[name]
            assert 0 <= k5 <= n5 and 0 <= k3 <= n3
            r = first.loc[name]
            assert n5 + n3 == r.total_obs
            assert abs((k5 / n5 if n5 else 0) - r.c_to_t) < 0.000051
            assert abs((k3 / n3 if n3 else 0) - r.g_to_a) < 0.000051
            row.update(ct_events=k5, ct_eligible=n5, ga_events=k3, ga_eligible=n3)
        per_contig.append(row)
save("AMBER-models", models)
save("AMBER-contigs", per_contig)
f = pd.DataFrame(
    frequencies, columns=["genome", "library", "end", "rank", "events", "eligible"]
)
pool = (
    f[f.genome == "bin_93"]
    .groupby(["genome", "end", "rank"], as_index=False)[["events", "eligible"]]
    .sum()
)
pool["library"] = "pool"
f = pd.concat([f, pool], ignore_index=True)
assert (f.events <= f.eligible).all()
f.to_csv(out / "AMBER-profiles.tsv", sep="\t", index=False)
summaries = []
for (name, lib), data in f.groupby(["genome", "library"]):
    item = dict(genome=name, library=lib)
    for label, subset in [
        ("first", data[data["rank"] == 1]),
        ("inner", data[data["rank"].between(11, 15)]),
    ]:
        for end in ["5p", "3p", "both"]:
            x = subset if end == "both" else subset[subset.end == end]
            for k in ["events", "eligible"]:
                item["_".join([label, end, k])] = x[k].sum()
    summaries.append(item)
controls = pd.read_excel(
    replay
    / "supplement-inputs/outputs/Section5-20261218/gene-contig-damage/Contig-damage.xlsx",
    sheet_name="All controls",
)
controls = controls[controls.method == "amber_interior"]
genes = controls[controls.scope.str.startswith("k")][
    ["bin", "scope", "genes"]
].drop_duplicates()
assert not genes.duplicated(["bin", "scope"]).any()
for item in summaries:
    a = controls[
        (controls["bin"] == item["genome"])
        & (controls.library.astype(str) == item["library"])
        & (controls.scope == "all")
    ]
    assert len(a) == 1
    for part, base in [("first", ""), ("inner", "rank11_15_")]:
        for col in ["events", "eligible"]:
            assert item[part + "_both_" + col] == a.iloc[0][base + col]
save("AMBER-counts", summaries)
fits = []
profiles = {}
for line in (here / "cases.tsv").read_text().splitlines():
    number, mode, ends = line.split()
    name = "bin_" + number
    folder = (
        run / "fits" / (number + "-" + mode + ("-outer" if ends == "outer" else ""))
    )
    config = yaml.safe_load((folder / "config.yaml").read_text())
    assert (
        config["version"] == "0.38.0"
        and config["bayesian"]
        and config["max_position"] == 35
    )
    assert config["damage_mode"] == mode and config["forward_only"] == (ends == "outer")
    d = pd.read_parquet(folder / "out/results" / (name + ".results.parquet"))
    x = pd.read_parquet(folder / "out/mismatches" / (name + ".mismatches.parquet"))
    ids = set(targets[name])
    if mode == "local":
        assert set(d.tax_id) == ids and len(d) == len(ids)
    else:
        # The global mode labels its pooled row with the first BAM sequence.
        assert len(d) == 1
    assert d["N_reads"].sum() == (5426111 if number == "32" else 263356)
    profiles[name, mode, ends] = x.groupby("position")[["k", "N"]].sum().sort_index()
    for r in d.itertuples():
        assert np.isclose(r.damage / r.damage_std, r.significance, rtol=1e-5)
        fits.append(
            dict(
                genome=name,
                scope=mode,
                ends=ends,
                contig=r.tax_id if mode == "local" else "All",
                records=r.N_reads,
                Dmax=r.damage,
                damage_std=r.damage_std,
                significance=r.significance,
                A_std=r.A_std,
                above_threshold=bool(
                    r.damage >= 0.11 and r.significance > 2 and r.N_reads >= 134
                ),
            )
        )
for key, p in profiles.items():
    name, mode, ends = key
    if mode == "local":
        pd.testing.assert_frame_equal(
            p, profiles[name, "global", ends], check_dtype=False
        )
    if ends == "outer":
        pd.testing.assert_frame_equal(
            p, profiles[name, mode, "both"].loc[1:], check_dtype=False
        )
d = pd.DataFrame(fits)
assert np.isfinite(d[["Dmax", "damage_std", "significance", "A_std"]]).all().all()
d = d.merge(
    genes.rename(columns={"bin": "genome", "scope": "contig"}),
    on=["genome", "contig"],
    how="left",
    validate="many_to_one",
)
d = d.sort_values(["genome", "scope", "ends", "contig"])
for scope in ["global", "local"]:
    sub = d[d.scope == scope]
    sub.to_csv(out / ("metaDMG-" + scope + ".tsv"), sep="\t", index=False)
    print(
        sub.groupby(["genome", "ends"])
        .agg(
            {
                "records": "sum",
                "contig": "count",
                "Dmax": "median",
                "above_threshold": "sum",
            }
        )
        .to_string()
    )
