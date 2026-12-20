"""Reconcile focal BioSample metadata with the original reference catalogue."""

from pathlib import Path
import csv, sys, hashlib, collections

panel, modern, legacy, out = map(Path, sys.argv[1:])
assert (
    hashlib.sha256(modern.read_bytes()).hexdigest()
    == "4271e5f8af2ec193f73b5bd6b7cda60c7fc29dbada03ba9067ebb35dd04a0747"
)
assert (
    hashlib.sha256(legacy.read_bytes()).hexdigest()
    == "ba42d4ec04649812e7f3ef15c712ca85737438df158719fcc6a5d8f91a04d01e"
)


def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


focal = {r["tip"]: r for r in read(modern)}
catalogue = {r["#New-taxID"]: r["#Sample-description"] for r in read(legacy)}
group = {
    "BEO-LC": ("Active layer", ""),
    "BEO-FC": ("Permafrost", ""),
    "BEO-ref": ("Peat", ""),
    "BEO-inc": ("Peat", "Incubation"),
    "Chersky": ("Floodplain", "Unassigned"),
    "Toolik": ("Wet sedge", "Mesocosm"),
    "Tibet": ("Soil", "Incubation"),
    "Bonanza": ("Bog", ""),
}


def annotate(accession):
    desc = catalogue[accession].lower()
    for key, label in [
        ("rice field soil", "Rice field"),
        ("bioreactor", "Bioreactor"),
        ("active layer", "Active layer"),
        ("permafrost soil", "Permafrost soil"),
        ("blanket bog", "Bog"),
        ("peat", "Peatland"),
        ("bogs , mires and fens", "Peatland"),
        ("tundra", "Tundra soil"),
        ("wetland", "Wetland soil"),
        ("freshwater", "Freshwater"),
        ("marine sediment", "Marine sediment"),
        ("groundwater", "Groundwater"),
        ("drilling core", "Core sediment"),
        ("sediment", "Sediment"),
        ("soil", "Soil"),
    ]:
        if key in desc:
            return label
    raise ValueError(accession)


rows = []
for r in read(panel):
    t = r["tip"]
    a = r["accession"].removeprefix("outgroup_")
    region, experiment, record = "", "", ""
    if t in focal:
        v = focal[t]
        assert a == v["genome"]
        label, experiment = group[v["context_group"]]
        desc, region, record, src = (
            v["habitat"],
            v["region"],
            v["BioSample"],
            v["sample_source"],
        )
    elif t == "bin_32":
        label, desc, region, record, src = (
            "Ancient sediment",
            "Kap København deposit",
            "Greenland",
            "119_50",
            "KapK sample manifest",
        )
    elif a == "GCF000251105":
        assert "HZ254" in catalogue[a]
        label, desc, record, src = (
            "Rice field",
            "HZ254 isolate from Chinese rice field soil",
            "HZ254",
            "https://doi.org/10.1371/journal.pone.0035279",
        )
    else:
        desc = catalogue[a].strip()
        label = annotate(a)
        src = "methanoflorens_metadata.txt"
    rows.append([t, a, label, experiment, region, record, desc, src])
assert (
    len(rows) == len(set(x[0] for x in rows)) == 92
    and len(focal) == 19
    and set(focal) <= set(x[0] for x in rows)
)
assert collections.Counter(x[3] for x in rows) == {
    "": 83,
    "Unassigned": 1,
    "Incubation": 6,
    "Mesocosm": 2,
}
with out.open("w") as w:
    writer = csv.writer(w, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "tip",
            "accession",
            "habitat",
            "treatment",
            "focal_region",
            "sample",
            "description",
            "source",
        ]
    )
    writer.writerows(rows)
print(collections.Counter(x[2] for x in rows))
