"""Recompute the four-model clock table from the 22-tip BEAST2 traces."""

from pathlib import Path
import csv, io, sys, zipfile, hashlib
import numpy as np


def rows(archive, name):
    return list(
        csv.DictReader(io.StringIO(archive.read(name).decode()), delimiter="\t")
    )


def interval(x):
    # Shortest empirical 95% interval, matching coda::HPDinterval.
    y = np.sort(x)
    n = round(len(y) * 0.95)
    i = np.argmin(y[n:] - y[:-n])
    return f"{np.median(y):.4f} ({y[i]:.4f}–{y[i+n]:.4f})"


def trace(z, path, steps, every):
    with z.open(path) as f:
        header = (
            next(line for line in f if line.startswith(b"Sample\t"))
            .decode()
            .strip()
            .split("\t")
        )
        x = np.loadtxt(f, delimiter="\t")
    assert np.array_equal(x[:, 0], np.arange(0, steps + 1, every)), path
    kept = x[x[:, 0] > steps / 5]
    return dict(zip(header, kept.T))


def run(root, out, rate_out=None):
    expected = {
        n: d
        for d, n in (
            s.split()
            for s in Path(__file__).with_name("inputs.sha256").read_text().splitlines()
        )
    }
    for name, digest in expected.items():
        with (root / name).open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError(name)
    summary = [
        [
            "design",
            "age_prior_Ma",
            "bin_32_Ma",
            "bin_93_Ma",
            "P_younger_prior",
            "P_younger_posterior",
            "background_rate",
            "bin_32_rate",
            "bin_93_rate",
            "bin_32_over_background",
            "bin_93_over_background",
        ]
    ]
    used = set()
    # Probability that bin_32 evolves more slowly than the background (Table 30).
    slower = [["design", "P_slower_prior", "P_slower_posterior"]]
    with zipfile.ZipFile(root / "beast2-runs.zip") as z:
        for tag in ("OL", "L", "F27", "F54"):
            free = tag.startswith("F")
            prefix = "free" if free else "fixed"
            sub = "estimates/" + tag + "/"
            manifest = rows(
                z, sub + ("models-free22.tsv" if free else "models-both22.tsv")
            )
            scores = rows(z, sub + "estimates.tsv")
            assert len(manifest) == 16 and all(
                r["diagnostic_pass"] == "TRUE" for r in scores
            )
            prob = {}
            slow = {}
            for mode in ("prior", "data"):
                parts = []
                for r in manifest:
                    if r["mode"] != mode:
                        continue
                    assert (r["mask"] if free else r["clock"]) == tag
                    assert (r["ntax"], r["nsites"]) == ("22", "291931")
                    assert (
                        r["alignment_sha"] == expected["Uboth.fa"]
                        and r["tree_sha"] == expected["Uboth.treefile"]
                    )
                    folder = prefix + "/clock/" + r["case"] + "/"
                    assert folder not in used
                    used.add(folder)
                    assert (
                        hashlib.sha256(z.read(folder + "model.xml")).hexdigest()
                        == r["xml_sha"]
                    )
                    assert z.getinfo(folder + "sample.trees").file_size > 0
                    parts.append(
                        trace(
                            z,
                            folder + "trace.log",
                            int(r["steps"]),
                            int(r["log_every"]),
                        )
                    )
                assert len(parts) == 8 and all(
                    p.keys() == parts[0].keys() for p in parts
                )
                d = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
                a93 = d["height(long_unmerged)"] / 1e6
                a32 = d["height(original)"] / 1e6 if free else np.full_like(a93, 1.92)
                assert np.isfinite(a32).all() and np.isfinite(a93).all()
                prob[mode] = np.mean(a93 < a32)
                if tag != "L":
                    slow[mode] = np.mean(d["rateOriginal"] < d["clockRate"])
                archived = next(
                    r
                    for r in rows(z, sub + "age-difference.tsv")
                    if r["series"] == mode
                )
                assert (
                    len(a93) == int(archived["draws"])
                    and abs(prob[mode] - float(archived["prob_younger"])) < 1e-10
                )
            if tag != "L":
                slower.append(
                    [tag, round(float(slow["prior"]), 4), round(float(slow["data"]), 4)]
                )
            bg = d["clockRate"] * 1e9
            r32 = d["rateOriginal"] * 1e9 if tag != "L" else bg
            r93 = d["rateLong"] * 1e9
            summary.append(
                [
                    tag,
                    "0–5.4" if tag == "F54" else "0–2.7",
                    interval(a32) if free else "1.92 fixed",
                    interval(a93),
                    round(float(prob["prior"]), 4),
                    round(float(prob["data"]), 4),
                    interval(bg),
                    interval(r32) if tag != "L" else "background",
                    interval(r93),
                    interval(r32 / bg) if tag != "L" else "1 fixed",
                    interval(r93 / bg),
                ]
            )
    assert len(used) == 64
    with out.open("w") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(summary)
    if rate_out:
        with rate_out.open("w") as f:
            csv.writer(f, delimiter="\t", lineterminator="\n").writerows(slower)
    print("64 trace files, four models,", out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    run(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]) if len(sys.argv) > 3 else None)
