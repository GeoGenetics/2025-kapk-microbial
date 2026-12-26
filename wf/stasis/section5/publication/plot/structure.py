from pathlib import Path
import numpy as np, pandas as pd, hashlib, sys
from Bio.SeqUtils import seq1
from PIL import Image
from scipy.spatial.transform import Rotation
from pymol import cmd

a = Path.cwd()


def table(p):
    return pd.read_csv(a / p, sep="\t", keep_default_na=False)


sites = pd.read_csv("Figure-sites.tsv", sep="\t")
cols = table("subunits.tsv").set_index("protein")["hex"].to_dict()
name = sys.argv[1]
quality = int(sys.argv[2])
nsites, ncomp = {"Mtr8": (37, 1421), "TyrRS": (21, 331), "MCM": (4, 664)}[name]
big = name == "Mtr8"
R = np.loadtxt(name + "-rotation.tsv")
if big:
    d = table("A01-Mtr8.tsv")
    d["group"] = "Mtr" + d["sub"]
    U = np.loadtxt(a / "angle.tsv")
else:
    d = table("projection.tsv").query("model==@name").copy()
    d["group"] = name
    d["eligible"] = d.all_regions
    raw = (a / (name + ".mesh")).read_bytes()
    pts = np.frombuffer(raw, "<f4", offset=12).reshape(-1, 3)[-nsites:]
    xyz0 = d[d.variable][["Cartn_x", "Cartn_y", "Cartn_z"]].to_numpy(float)
    u, _, vt = np.linalg.svd(xyz0.T @ pts)
    U = u @ vt
    assert np.allclose(xyz0 @ U, pts, atol=0.00005)
assert d.eligible.sum() == ncomp and d.variable.sum() == nsites
target = sites[sites.group.str.startswith("Mtr") if big else sites.group == name]
assert set(zip(target.group, target.pos)) == set(
    zip(d[d.variable].group, d[d.variable].pos)
)
xyz = d[["Cartn_x", "Cartn_y", "Cartn_z"]].to_numpy(float)
# Original modern coordinates supply the camera only. Superpose a single rigid body per model.
folds = Path("../structure").resolve()


def align(x, y):
    u, s, vt = np.linalg.svd((x - x.mean(axis=0)).T @ (y - y.mean(axis=0)))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    return u @ vt


pred = pd.read_csv(folds / "audit" / (name + "-consensus.tsv"), sep="\t")
stats = pd.read_csv(folds / "audit/models.tsv", sep="\t")
(rec,) = stats[
    (stats.model == name) & (stats.source == "consensus") & (stats["rank"] == 1)
].itertuples()
(pdb,) = folds.glob("predictions/" + rec.pdb)
assert hashlib.sha256(pdb.read_bytes()).hexdigest() == rec.sha256
assert list(zip(d.chain, d.pos, d.variable, d.eligible)) == list(
    zip(pred.chain, pred.pos, pred.variable, pred.comparable)
)
anc = pred[["Cartn_x", "Cartn_y", "Cartn_z"]].to_numpy(float)
ok = (pred.comparable & (pred.pLDDT >= 70)).values
if big:
    ok = ok & pred.protein.isin(list("BCDEFG")).values
assert ok.sum() >= 100
U = align(anc[ok], xyz[ok]) @ U
xyz = anc
assert (pred.loc[pred.variable, "aa"] == pred.loc[pred.variable, "model_aa"]).all()
d["AA"] = d["template_aa"] = pred.model_aa.to_numpy()
cmd.reinitialize()
cmd.set("max_threads", 2)
cmd.load(str(pdb), "fold", quiet=1)
atoms = cmd.get_model("fold & name CA").atom
assert len(atoms) == len(d) and np.allclose(
    xyz, [at.coord for at in atoms], atol=0.0001
)
assert all(
    (at.chain, int(at.resi)) == (r.chain, r.pos)
    and seq1(at.resn) == (r.AA if big else r.template_aa)
    for at, r in zip(atoms, d.itertuples())
)
T = U @ R
assert np.linalg.det(T) > 0.999 and np.allclose(T.T @ T, np.eye(3))
ca = xyz @ T
if name == "TyrRS":
    # Fit the square allocation while retaining marker separation.
    scores = []
    for angle in range(-85, 86):
        rot = Rotation.from_euler("z", angle, degrees=True).as_matrix()
        w, h = np.ptp((ca @ rot)[:, :2], axis=0)
        scores.append((max(w, h) - 0.001 * min(w, h) + 0.005 * abs(angle), angle))
    angle = min(scores)[1]
    T = T @ Rotation.from_euler("z", angle, degrees=True).as_matrix()
    ca = xyz @ T
cc = cmd.get_coords("fold", 1) @ T
centre = (ca.min(axis=0) + ca.max(axis=0)) / 2
ca = ca - centre
cmd.load_coords(cc - centre, "fold", state=1)
assert np.allclose(cmd.get_coords("fold & name CA"), ca, atol=0.0001)


def rgb(code):
    return [int(code[i : i + 2], 16) / 255 for i in [0, 2, 4]]


for c, code in cols.items():
    cmd.set_color("kap" + c, rgb(code))
cmd.set_color("variant", rgb("170E40"))
cmd.set_color("uncalled", rgb("CCCFCE"))
cmd.hide("everything")
cmd.show("cartoon", "fold")
cmd.dss("fold")
for chain, g in d.groupby("chain", sort=False):
    cmd.color("kap" + (g["sub"].iloc[0] if big else name), "chain " + chain)


def sel(x):
    return " or ".join(
        "(chain " + ch + " and resi " + "+".join(map(str, g.pos)) + ")"
        for ch, g in x.groupby("chain")
    )


cmd.select("vc", sel(d[d.variable]))
cmd.select("nc", sel(d[~d.eligible]))
assert (
    cmd.count_atoms("vc & name CA") == nsites
    and cmd.count_atoms("fold & name CA & !nc") == ncomp
)
cmd.color("uncalled", "nc")
cmd.color("variant", "vc")
if big:
    # This protruding tail is neither a structural contact nor a connector.
    # Hide only the contiguous, very-low-confidence N terminus in the display.
    f = pred[pred.protein == "F"]
    first = int(f.loc[f.pLDDT >= 50, "pos"].min())
    tail = f[f.pos < first]
    assert first == 25 and len(tail) == 24 and not tail.variable.any()
    assert set(tail.chain) == {"F"} and (tail.pLDDT < 50).all()
    cmd.hide("cartoon", "chain F and resi 1-24")
cmd.show("sticks", "vc & (sidechain or name CA or (resn GLY & name N+C))")
cmd.bg_color("white")
for key, val in dict(
    orthoscopic=1,
    ray_opaque_background=0,
    ray_trace_mode=0,
    ray_trace_color="0x41494D",
    ray_trace_gain=0.04,
    antialias=quality,
    depth_cue=0,
    ray_trace_fog=0,
    cartoon_fancy_helices=0,
    cartoon_fancy_sheets=1,
    cartoon_flat_sheets=1,
    cartoon_smooth_loops=1,
    cartoon_highlight_color=-1,
    cartoon_loop_radius=0.32,
    cartoon_rect_width=0.36,
    cartoon_rect_length=1.38,
    cartoon_oval_length=1.39,
    cartoon_oval_width=0.30,
    cartoon_discrete_colors=1,
    cartoon_side_chain_helper=0,
    cartoon_round_helices=0,
    cartoon_sampling=14,
    cartoon_loop_quality=14,
    specular=0.17,
    shininess=28,
    ambient=0.54,
    direct=0.41,
    reflect=0.39,
    ray_shadows=1,
    stick_radius=0.59,
    stick_quality=16,
).items():
    cmd.set(key, val)
w, h = np.ptp(ca[:, :2], axis=0) + 14
W = (800 if quality == 0 else 1690) if big else (600 if quality == 0 else 1220)
H = round(W * h / w)
cmd.viewport(W, H)
cmd.set("field_of_view", 20)
dist = h / (2 * np.tan(np.pi / 18))
cmd.set_view(
    tuple(np.eye(3).flatten()) + (0, 0, -dist, 0, 0, 0, dist - 130, dist + 130, 20)
)
cmd.png(name + ".png", width=W, height=H, ray=1, quiet=1)
# The same camera and axes are held throughout. Keep buried sites legible by
# rendering the selected side chains separately and projecting them in place.
im = Image.open(name + ".png").convert("RGBA")
box = im.getbbox()
cmd.hide("cartoon", "fold")
cmd.show("sticks", "vc & (sidechain or name CA+N+C)")
cmd.set("stick_radius", 0.68 if name != "TyrRS" else 0.51)
cmd.png("work/" + name + "-sticks.png", width=W, height=H, ray=1, quiet=1)
sticks = Image.open("work/" + name + "-sticks.png").convert("RGBA")
assert sticks.size == im.size
im = Image.alpha_composite(im, sticks)
alpha = np.array(sticks)[:, :, 3]
from scipy.ndimage import distance_transform_edt

distance = distance_transform_edt(alpha < 128)
ind = np.round((ca[d.variable, :2] / [w, -h] + 0.5) * [W, H]).astype(int)
near = distance[ind[:, 1], ind[:, 0]] * w / W
assert max(near) < 0.35, max(near)
print(
    "variable positions", len(ind), "max projected C-alpha to stick ink in A", max(near)
)
if not big:
    # Consistent clear margin for the two monomers within their original panels.
    x, y, x1, y1 = im.getbbox()
    b = round(W * 0.018)
    im = im.crop((x - b, y - b, x1 + b, y1 + b))
im.save(name + ".png")
pd.DataFrame(
    {
        "model": name,
        "protein": d[d.variable].group,
        "pos": d[d.variable].pos,
        "chain": d[d.variable].chain,
        "CA_gap_A": near,
        "source": pdb.name,
        "sha256": hashlib.sha256(pdb.read_bytes()).hexdigest(),
    }
).to_csv("work/" + name + "-sites.tsv", sep="\t", index=False)

print(name, W, H, box, cmd.get_version()[0], flush=True)
d["cx"] = 0.5 + ca[:, 0] / w
d["cy"] = 0.5 + ca[:, 1] / h
d["cz"] = ca[:, 2]
d[["group", "pos", "chain", "variable", "eligible", "cx", "cy", "cz"]].to_csv(
    "work/" + name + "-coords.tsv", sep="\t", index=False
)
assert box[0] > 0 and box[1] > 0 and box[2] < W and box[3] < H
