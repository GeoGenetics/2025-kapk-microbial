"""Hold homologues fixed for all modelling backgrounds. Change every query row, including repeated unpaired rows."""

from pathlib import Path
import pandas as pd, numpy as np, hashlib, re, json

base = Path.cwd()
q = json.load(open("queries.json"))
rows = []
for mod, src in [
    ("Mtr8", "mtr8/ready/A01_EDCBAFGH.a3m"),
    ("TyrRS", "batch/cf/ready/unit08/E027_M.a3m"),
    ("MCM", "batch/cf/ready/unit30/E023_M.a3m"),
]:
    p = base / Path(src).name
    lines = p.read_text().splitlines()
    i = int(lines[0].startswith("#"))
    orig = lines[i + 1]
    ctrl = pd.read_csv(f"control/{mod}-modern.tsv", sep="\t")
    assert orig == "".join(ctrl.model_aa)
    subs = "EDCBAFGH" if mod == "Mtr8" else [mod]
    n = len(orig)
    offsets = np.cumsum([0] + [len(q["consensus"][k]) for k in subs])
    assert offsets[-1] == n
    queryrows = {i + 1: (0, n)}
    seen = {}
    if i:
        for j in range(3, len(lines), 2):
            if re.fullmatch(">10[12345678]", lines[j]):
                ix = int(lines[j][1:]) - 101
                l, r = offsets[ix : ix + 2]
                assert lines[j + 1] == "-" * l + orig[l:r] + "-" * (n - r), (ix, j)
                queryrows[j + 1] = (l, r)
                seen[ix] = seen.get(ix, 0) + 1
        assert len(seen) == 8
    homologues = [
        re.sub("[a-z]", "", lines[j])
        for j in range(i + 1, len(lines), 2)
        if j not in queryrows
    ]
    assert all(len(s) == n for s in homologues)
    for arm in ["consensus", "assembly"]:
        label = "bin32_" + mod + "_" + arm
        dest = Path("matched") / ("Mtr8_" + arm if mod == "Mtr8" else "single")
        dest.mkdir(parents=True, exist_ok=True)
        query = "".join(q[arm][k] for k in subs)
        changed = [j for j in range(n) if orig[j] != query[j]]
        depth = min([sum(s[k] != "-" for s in homologues) for k in changed], default=-1)
        data = lines.copy()
        for j, (l, r) in queryrows.items():
            data[j] = "-" * l + query[l:r] + "-" * (n - r)
        if not i:
            data[0] = ">" + label
        assert data[i + 1] == query and all(
            lines[j] == data[j] for j in range(i + 1, len(lines)) if j not in queryrows
        )
        target = dest / (label + ".a3m")
        target.write_text("\n".join(data) + "\n")
        rows.append(
            [
                label,
                n,
                len(queryrows),
                len(homologues),
                len(changed),
                depth,
                hashlib.sha256(p.read_bytes()).hexdigest(),
                hashlib.sha256(target.read_bytes()).hexdigest(),
            ]
        )
df = pd.DataFrame(
    rows,
    columns="model aa query_rows homologues differences min_depth source_hash target_hash".split(),
)
df.to_csv("matched.tsv", sep="\t", index=False)
print(df.iloc[:, :6].to_string(index=False))
