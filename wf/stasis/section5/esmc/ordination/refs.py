import concurrent.futures as cf, requests, gzip, hashlib
from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from collections import Counter
import io


def fetch(ref):
    p = Path("pdb") / (ref + ".cif.gz")
    if not p.exists():
        r = requests.get("https://files.rcsb.org/download/" + p.name, timeout=45)
        r.raise_for_status()
        assert (
            gzip.decompress(r.content)
            .lower()
            .startswith(("data_" + ref[:4]).lower().encode())
        )
        p.write_bytes(r.content)
    v = MMCIF2Dict(io.StringIO(gzip.decompress(p.read_bytes()).decode()))
    lines = [
        ref
        + " "
        + str(p.stat().st_size)
        + " "
        + hashlib.sha256(p.read_bytes()).hexdigest()[:10]
    ]
    for a, b, n in zip(
        v["_entity.id"], v["_entity.pdbx_description"], v["_entity.type"]
    ):
        if n == "water":
            continue
        t = {
            k
            for k, i in zip(
                v["_atom_site.auth_asym_id"], v["_atom_site.label_entity_id"]
            )
            if i == a
        }
        sym = {
            k
            for k, i in zip(
                v["_atom_site.label_comp_id"], v["_atom_site.label_entity_id"]
            )
            if i == a
        }
        lines.append(
            str(a)
            + " "
            + ",".join(sorted(t))[:22]
            + " "
            + (list(sym)[0] if len(sym) == 1 else "-")
            + " "
            + b[:90]
        )
    return "\n".join(lines)


def safe(r):
    try:
        return fetch(r)
    except Exception as e:
        return r + " " + str(e)[:140]


with cf.ThreadPoolExecutor(5) as pool:
    for text in pool.map(
        safe, ["1J1U-assembly1", "2CYB", "6MII", "9QTR", "9QTP", "9QTQ", "8Q54"]
    ):
        print(text, flush=True)
