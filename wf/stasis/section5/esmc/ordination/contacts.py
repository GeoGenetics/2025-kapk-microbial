"""Transfer experimental contact positions through independent sequence and structure maps."""

from Bio.PDB import PDBParser, MMCIFParser
from Bio.SeqUtils import seq1
from Bio import Align
from Bio.Align import substitution_matrices
import pandas as pd, numpy as np, sys, gzip, subprocess, re, hashlib
from pathlib import Path
from scipy.spatial import cKDTree

if not __debug__:
    raise ValueError("Run without -O")
g = Path(sys.argv[1])
ac = g.parent / "across"


def rd(f):
    return pd.read_csv(f, sep="\t", keep_default_na=False)


a = rd(ac / "focal-retention.tsv")
a["protein"] = np.where(
    a["sub"] != "",
    "Mtr" + a["sub"],
    np.where(a.gene == "k141_72789_25", "TyrRS", "MCM"),
)
mtr = rd(ac / "A01-Mtr8.tsv")
af = PDBParser(QUIET=True)
pdb = af.get_structure(
    "M",
    next(
        (g.parent.parent / "protein22/mtr8/complex-25219674").glob(
            "*unrelaxed_rank_001*.pdb"
        )
    ),
)[0]
models = {
    "Mtr" + sub: pdb[chain] for sub, chain in mtr.groupby("sub").chain.first().items()
}
for n in ("MCM", "TyrRS"):
    t = rd(ac / ("plotted-" + n + ".tsv")).iloc[0]
    f = ac / t.file
    assert hashlib.sha256(f.read_bytes()).hexdigest() == t.sha256
    models[n] = af.get_structure(n, f)[0][t.chain]
aligner = Align.PairwiseAligner(
    mode="global",
    substitution_matrix=substitution_matrices.load("BLOSUM62"),
    open_gap_score=-11,
    extend_gap_score=-1,
)


def ca(c):
    return [r for r in c if r.id[0] == " " and "CA" in r]


def sequence(rs):
    return "".join(seq1(r.resname) for r in rs)


def atoms(rs):
    return np.array([a.coord for r in rs for a in r if a.element not in ("H", "D")])


def tm(rs, name):
    f = Path("pdb") / (name + ".pdb")
    f.write_text(
        "".join(
            f"ATOM  {i:5d}  CA  {r.resname:>3} A{i:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 80.00           C  \n"
            for i, r in enumerate(rs, 1)
            for x, y, z in [r["CA"].coord]
        )
        + "END\n"
    )
    return str(f)


def mapped(m, exp, name):
    s1, s2 = sequence(m), sequence(exp)
    al = aligner.align(s1, s2)[0]
    seqmap = {i: j for i, j in al.indices.T if i >= 0 and j >= 0}
    v = subprocess.check_output(
        [sys.argv[2], tm(m, name + "model"), tm(exp, name + "ref")], text=True
    )
    Path("pdb", name + ".tm").write_text(v)
    lines = v.strip().splitlines()
    x, links, y = lines[-3:]
    assert x.replace("-", "") == s1 and y.replace("-", "") == s2, (name, lines[-1][:40])
    i = j = -1
    both = {}
    for aa, l, bb in zip(x, links, y, strict=True):
        i += aa != "-"
        j += bb != "-"
        if (
            aa != "-"
            and bb != "-"
            and l == ":"
            and seqmap.get(i) == j
            and m[i]["CA"].bfactor >= 70
        ):
            both[i] = j
    return both


plan = [
    ("1J1U-assembly1", "TyrRS", "A", {"Tyr": ["TYR"], "tRNA": ["RNA"]}),
    ("2CYB", "TyrRS", "B", {"Tyr": ["TYR"]}),
    ("9QTR", "MtrA", "A", {"corrinoid": ["B13"]}),
    ("9QTP", "MtrH", "o", {"MtrB/F": ["MtrBF"]}),
]
for c in "CDE":
    plan += [
        ("8Q54", "Mtr" + c, c, {"CoM": ["COM"], "sodium": ["NA"]}),
        ("9QTQ", "Mtr" + c, dict(C="G", D="J", E="M")[c], {"sodium": ["NA"]}),
    ]
for c in "ABCDEF":
    plan.append(("6MII", "MCM", c, {"DNA": ["DT"], "nucleotide": ["ADP", "08T"]}))
db = {}
out = []
for ref, n, c, groups in plan:
    if ref not in db:
        with gzip.open("pdb/" + ref + ".cif.gz", "rt") as f:
            db[ref] = MMCIFParser(QUIET=True).get_structure(ref, f)[0]
    structure = db[ref]
    target = ca(models[n])
    source = ca(structure[c])
    assert [r.id[1] for r in target] == list(range(1, len(target) + 1))
    coord = mapped(target, source, ref + n + c)
    for ligand, types in groups.items():
        focus = [
            r
            for ch in structure
            for r in ch
            if (r.resname in types and (r.resname != "TYR" or r.id[0] != " "))
            or (
                "RNA" in types
                and ch.id.startswith("B")
                and r.resname not in ("MG", "HOH")
            )
            or ("MtrBF" in types and ch.id in ("E", "P") and r.id[0] == " ")
        ]
        assert focus, (ref, ligand)
        kd = cKDTree(atoms(focus))
        for i, j in coord.items():
            r = source[j]
            dist = float(kd.query(atoms([r]))[0].min())
            out.append(
                [
                    ref,
                    n,
                    c,
                    i + 1,
                    seq1(target[i].resname),
                    r.id[1],
                    seq1(r.resname),
                    ligand,
                    dist,
                ]
            )
d = pd.DataFrame(
    out,
    columns=[
        "pdb",
        "protein",
        "chain",
        "pos",
        "model_aa",
        "pdb_position",
        "pdb_aa",
        "ligand",
        "angstrom",
    ],
)
q = d.merge(
    a[["protein", "pos", "aa", "called", "different", "all_regions"]],
    on=["protein", "pos"],
    validate="m:1",
)
q["variable"] = q.different > 0
q.to_csv("contacts.tsv", sep="\t", index=False)
# Pool chain copies by minimum distance on aligned positions. Distinct templates remain separate.
z = q.sort_values("angstrom").drop_duplicates(["pdb", "protein", "pos", "ligand"])
print(
    "PDB family ligand mapped variable within5 variable5 within8 variable8 nearest_variable"
)
for key, v in z.groupby(["pdb", "protein", "ligand"]):
    b = v[v.variable]
    print(
        *key,
        len(v),
        len(b),
        sum(v.angstrom <= 5),
        sum(b.angstrom <= 5),
        sum(v.angstrom <= 8),
        sum(b.angstrom <= 8),
        "" if b.empty else str(b.pos.iloc[0]) + "@" + str(round(b.angstrom.iloc[0], 2)),
    )
print(
    z[(z.protein == "TyrRS") & (z.pos == 112)][
        ["pdb", "ligand", "pdb_position", "pdb_aa", "angstrom"]
    ].to_string(index=False)
)
z.to_csv("distinct-contacts.tsv", index=False, sep="\t")
