"""Check 5 ranks against frozen KapK coding sequences. Summarise geometry only at eligible, high-confidence sites."""

from pathlib import Path
from Bio.SeqUtils import seq1
import numpy as np, pandas as pd, sys, hashlib, json


def read(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


q = json.load(open("queries.json"))
focal = read("positions.tsv")
features = read("../plot/Figure-sites.tsv")
assert len(features) == 74


def expected(mod, arm):
    return {
        ch: q[arm][key]
        for ch, key in zip("ABCDEFGH", ("EDCBAFGH" if mod == "Mtr8" else [mod]))
    }


def paths(mod, arm):
    if arm == "modern":
        (f,) = set(read("modern.tsv").query("model==@mod").source)
        return Path("controls"), f.split("_unrelaxed")[0]
    return Path("predictions"), "bin32_" + mod + "_" + arm


def ca_read(p):
    atoms = [
        l
        for l in p.read_text().splitlines()
        if l.startswith("ATOM") and l[12:16].strip() == "CA"
    ]
    aa = "".join(seq1(r[17:20]) for r in atoms)
    keys = [(r[21], int(r[22:26])) for r in atoms]
    xyz = np.array([[float(r[j : j + 8]) for j in (30, 38, 46)] for r in atoms])
    assert np.isfinite(xyz).all() and len(set(keys)) == len(keys)
    return aa, keys, xyz


def kabsch(x, y):
    u, s, vt = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    t = u @ vt
    assert np.isclose(np.linalg.det(t), 1)
    return t, y.mean(0) - x.mean(0) @ t


def model(mod, arm, rank):
    p, prefix = paths(mod, arm)
    (pdb,) = p.glob(f"{prefix}_unrelaxed_rank_{rank:03d}_*.pdb")
    (sc,) = p.glob(f"{prefix}_scores_rank_{rank:03d}_*.json")
    aa, keys, xyz = ca_read(pdb)
    sub = list("EDCBAFGH") if mod == "Mtr8" else [mod]
    exp = expected(mod, arm if arm != "modern" else "consensus")
    assert keys == [(ch, j + 1) for ch, s in exp.items() for j in range(len(s))], pdb
    if arm != "modern":
        assert aa == "".join(exp.values()), pdb
    else:
        assert (
            hashlib.sha256(pdb.read_bytes()).hexdigest()
            == read("modern.tsv").query("model==@mod").sha256.iloc[0]
        )
    js = json.load(open(sc))
    L = len(aa)
    pl = np.array(js["plddt"])
    assert len(pl) == L and (pl >= 0).all() and (pl <= 100).all()
    if mod == "Mtr8":
        pae = np.array(js["pae"])
        assert pae.shape == (L, L) and np.isfinite(pae).all()
    df = pd.concat(
        [focal[focal.protein == k].sort_values("pos") for k in sub], ignore_index=True
    )
    df["model_aa"] = list(aa)
    df["pLDDT"] = pl
    df["chain"] = [i[0] for i in keys]
    df["group"] = ("Mtr" + df.protein) if mod == "Mtr8" else mod
    df["variable"] = [(g, j) in var for g, j in zip(df.group, df.pos)]
    assert (
        df.variable.sum() == {"Mtr8": 37, "TyrRS": 21, "MCM": 4}[mod]
        and df[df.variable].comparable.all()
    )
    if arm != "modern":
        assert (df.model_aa[df.aa != "X"] == df.aa[df.aa != "X"]).all()
    df[["Cartn_x", "Cartn_y", "Cartn_z"]] = xyz
    stats = [
        mod,
        arm,
        rank,
        L,
        round(pl.mean(), 2),
        js.get("ptm", ""),
        js.get("iptm", ""),
        round(pl[df.variable].min(), 2),
        int((pl[df.variable] < 70).sum()),
        pdb.name,
        hashlib.sha256(pdb.read_bytes()).hexdigest(),
    ]
    return df, xyz, stats


var = set(zip(features.group, features.pos))


def run(mods, arms, out):
    out = Path(out)
    out.mkdir(exist_ok=True)
    summary = []
    comparison = []
    for mod in mods:
        ref = {}
        for arm in ["modern"] + list(arms):
            for rank in range(1, 2 if arm == "modern" else 6):
                df, xyz, record = model(mod, arm, rank)
                summary.append(record)
                if rank == 1:
                    ref[arm] = (df, xyz)
                    df.to_csv(out / f"{mod}-{arm}.tsv", sep="\t", index=False)
                for name in ["modern", "consensus"]:
                    if name not in ref or rank == 1 and arm == name:
                        continue
                    rd, rx = ref[name]
                    common = (
                        df.comparable & (df.pLDDT >= 70) & (rd.pLDDT >= 70)
                    ).values
                    for group in ["all"] + (list("EDCBAFGH") if mod == "Mtr8" else []):
                        ix = (
                            common
                            if group == "all"
                            else common & (df.protein.values == group)
                        )
                        assert ix.sum() >= 5
                        R, t = kabsch(xyz[ix], rx[ix])
                        dist = np.linalg.norm(xyz[ix] @ R + t - rx[ix], axis=1)
                        comparison.append(
                            [
                                mod,
                                arm,
                                rank,
                                name,
                                group,
                                ix.sum(),
                                np.sqrt(np.mean(dist**2)),
                                np.median(dist),
                                np.percentile(dist, 90),
                            ]
                        )
    stats = pd.DataFrame(
        summary,
        columns="model source rank aa pLDDT pTM ipTM lowest_variable_pLDDT variable_below70 pdb sha256".split(),
    )
    stats.to_csv(out / "models.tsv", sep="\t", index=False)
    pd.DataFrame(
        comparison,
        columns="model source rank against chain n_ca rmsd_A median_A p90_A".split(),
    ).to_csv(out / "geometry.tsv", sep="\t", index=False)
    print(stats[stats["rank"] == 1].iloc[:, :9].to_string(index=False), flush=True)


if __name__ == "__main__":
    run(["Mtr8", "TyrRS", "MCM"], sys.argv[2:], sys.argv[1])
