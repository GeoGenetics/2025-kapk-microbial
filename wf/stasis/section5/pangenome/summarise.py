"""Summarise the Section 5 pangenome. Count genomes, not gene copies."""

import csv
from collections import defaultdict
from pathlib import Path
import sys
import networkx as nx

CODE = Path(__file__).resolve().parent
graph = Path(sys.argv[1])
out = Path(sys.argv[2])
out.mkdir()


def read(path, names=None):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t", fieldnames=names))


def write(name, rows):
    with open(out / name, "w") as f:
        writer = csv.DictWriter(
            f, fieldnames=rows[0], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


catalog = read(CODE / "catalog.tsv")
tips = {"G" + r["index"]: r["tip"] for r in catalog}
modern = set(tips.values()) - {"bin_32", "bin_93"}
assert len(modern) == 19
calls = read(
    graph / "focal.genes",
    "gene group gid ct_index contig start end strand partial name aa".split(),
)
by_id = {r["gene"]: r for r in calls}
members = read(graph / "U_1_1_3.genes.tsv")
edges = read(graph / "U_1_1_3.edges.tsv")
assert len(calls) == len(by_id) == len(members) == 35180
assert {r["gene"] for r in members} == by_id.keys()
nodes = {}
presence = defaultdict(set)
for m in members:
    call = by_id[m["gene"]]
    assert (call["contig"], call["name"]) == (m["contig"], m["name"])
    m.update(call, tip=tips[call["group"]])
    identity = (m["family"], m["component"])
    assert nodes.setdefault(m["node"], identity) == identity
    if m["tip"] in modern:
        presence[m["family"]].add(m["tip"])

dag = nx.DiGraph()
dag.add_nodes_from(nodes)
support = set()
for edge in edges:
    a, b = edge["source"], edge["target"]
    contigs = set(edge["supporting_contigs"].split(","))
    assert len(contigs) == int(edge["count"]) and nodes[a][1] == nodes[b][1]
    dag.add_edge(a, b)
    support.update((a, b, ct) for ct in contigs)
assert nx.is_directed_acyclic_graph(dag)
components = nx.number_weakly_connected_components(dag)
assert components == len({v[1] for v in nodes.values()})
write("members.tsv", members)

ring, families = [], {}
markers = {r["name"]: r["subunit"] for r in read(CODE / "mtr-annotations.tsv")}
assert len(markers) == 8 and set(markers.values()) == set("EDCBAFGH")
for m in members:
    if m["tip"] != "bin_32":
        continue
    cluster = m["family"]
    ring.append(
        dict(
            name=m["name"],
            contig=m["contig"],
            start=m["start"],
            end=m["end"],
            strand=m["strand"],
            family=cluster,
            modern=len(presence[cluster]),
            node=m["node"],
            component=m["component"],
        )
    )
    if m["name"] in markers:
        families[cluster] = markers[m["name"]]
assert len(families) == 8
assert len(ring) == len({r["name"] for r in ring}) == 2079
assert len({r["family"] for r in ring}) == 1762
write("ring.tsv", sorted(ring, key=lambda x: x["name"]))

# Require adjacent calls on one contig and direct support in the graph.
links = []
by_contig = defaultdict(list)
for m in members:
    if m["family"] in families:
        by_contig[m["tip"], m["contig"]].append(m)
for (tip, contig), group in sorted(by_contig.items()):
    group.sort(key=lambda m: int(m["gid"]))
    for x, y in zip(group, group[1:]):
        if int(x["gid"]) + 1 != int(y["gid"]):
            continue
        key = x["group"] + "_c" + x["ct_index"]
        a, b = x["node"], y["node"]
        assert (a, b, key) in support or (b, a, key) in support
        u, v = (x, y) if x["strand"] == "1" else (y, x)
        links.append(
            dict(
                tip=tip,
                contig=contig,
                component=u["component"],
                from_node=u["node"],
                to_node=v["node"],
                source=families[u["family"]],
                target=families[v["family"]],
                cooriented=u["strand"] == v["strand"],
            )
        )
write("mtr-edges.tsv", links)
counts = defaultdict(set)
for link in links:
    if link["tip"] in modern and link["cooriented"]:
        counts[link["source"], link["target"]].add(link["tip"])
write(
    "mtr-support.tsv",
    [
        dict(source=a, target=b, genomes=len(ids), tips=",".join(sorted(ids)))
        for (a, b), ids in sorted(counts.items())
    ],
)
write(
    "graph-stats.tsv",
    [
        dict(
            genomes=len(tips),
            genes=len(calls),
            nodes=len(nodes),
            edges=len(edges),
            components=components,
            bin32_genes=len(ring),
        )
    ],
)
for f in ("U_1_1_3.genes.tsv", "U_1_1_3.edges.tsv", "U.mcl"):
    (out / f).write_bytes((graph / f).read_bytes())
print("Verified", len(ring), "ring entries and", len(links), "Mtr gene adjacencies")
