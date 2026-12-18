"""Use the upstream Anvi'o graph engine on precomputed Prodigal/DIAMOND/MCL tables."""

import os, sys, csv, types, collections, ast
from argparse import Namespace
import networkx as nx

panel, minimum, cap = sys.argv[1:4]
minlinks = int(sys.argv[4]) if len(sys.argv) > 4 else 50
prefix = (
    panel + "_" + minimum + "_" + cap + ("_" + str(minlinks) if minlinks != 50 else "")
)


class Logger:
    def __getattr__(self, name):
        if name not in [
            "info_single",
            "info",
            "new",
            "update",
            "end",
            "increment",
            "warning",
        ]:
            raise KeyError(name)

        def write(*a, **kw):
            if name in ["warning", "info"]:
                print(*a, flush=True)

        return write


def engine_import():
    file = "pangenomegraphengine.py"
    source = ast.parse(open(file).read(), file)
    source.body = [
        n
        for n in source.body
        if not (
            isinstance(n, ast.Import)
            and n.names[0].name.startswith("anvio")
            or isinstance(n, ast.ImportFrom)
            and n.module.startswith("anvio")
        )
    ]
    mod = types.ModuleType("engine")
    mod.__dict__.update(
        terminal=Namespace(
            Run=Logger,
            Progress=Logger,
            pretty_print=str,
            pluralize=lambda s, n: s if n == 1 else s + "s",
        ),
        ConfigError=ValueError,
        anvio=Namespace(__version__="source"),
        constants=Namespace(gene_call_types={"CODING": 1}),
    )
    exec(compile(source, file, "exec"), mod.__dict__)
    return mod


engine = engine_import()
calls = collections.defaultdict(list)
info = {}
clusters = {}
for i, line in enumerate(open(panel + ".mcl")):
    for tag in line.split():
        n, g = tag.split("_")
        assert (n, int(g)) not in clusters
        clusters[n, int(g)] = "GC_%05d" % i
for r in csv.reader(open("focal.genes"), delimiter="\t"):
    tag, n, g, t, ct, lo, hi, d, partial, gname, aa = r
    if n == ("GX" if panel == "U" else "GU"):
        continue
    assert (n, int(g)) in clusters
    calls[n].append(
        dict(
            contig="c" + t,
            gene_callers_id=int(g),
            start=int(lo) - 1,
            stop=int(hi),
            direction="f" if d == "1" else "r",
            partial=int(partial != "00"),
            call_type=1,
            length=int(hi) - int(lo) + 1,
            source="prodigal",
        )
    )
    info[n + "_c" + t + ":" + g] = (tag, ct, gname, clusters[n, int(g)])
assert len(calls) == 21 and len(info) == len(clusters)
external = prefix + ".external"
with open(external, "w") as f:
    print("name", "contigs_db_path", sep="\t", file=f)
    for n in calls:
        print(n, "calls/" + n[1:] + ".gff", sep="\t", file=f)


class Adapt(engine.PangenomeGraphEngine):
    def _load_genome_hash_map(self):
        return {n: n for n in calls}

    def _load_genome_calls(self, genome_paths):
        assert set(genome_paths) == set(calls)
        return calls


opts = Namespace(
    external_genomes=external,
    genomes_storage="focal.genes",
    diamond_search_results=panel + ".diamond",
    locality_window=10,
    min_window_completeness=0,
    min_line_pair_hits=minlinks,
    fusion_min_line_pair_hits=0,
    orientation_tie_threshold=0.35,
    min_orientation_score=0.5,
    orientation_demotion_strategy="slimmest-margin",
    ranking_components="minbit,decision,support,uniqueness",
    ranking_mean="geometric",
    minbit_floor=0,
    minbit_prefilter=0,
    decision_floor=0,
    support_floor=0,
    uniqueness_floor=0,
    decision_tie_score=0,
    decision_boundary_score=0,
    min_ranking_score=0.1,
    fusion_top_bucket_k=1,
    fusion_seed=42,
    min_contig_chain=int(minimum),
    max_contigs_per_component=int(cap),
)
G, lines, names, owner, flip = Adapt(opts).process(gene_clusters=clusters)
assert nx.is_directed_acyclic_graph(G)
lookup = {}
with open(prefix + ".genes.tsv", "w") as f:
    print("node", "component", "gene", "contig", "name", "family", sep="\t", file=f)
    for k, data in G.nodes(data=True):
        for item in sorted(data["genes"]):
            assert item not in lookup
            lookup[item] = k
            print(k, data["component_id"], *info[item], sep="\t", file=f)
E = collections.defaultdict(set)
for j, line in enumerate(lines):
    order = line[::-1] if flip.get(j, False) else line
    nodes = [lookup[names[j] + ":" + str(a)] for a in order]
    for u, v in zip(nodes, nodes[1:]):
        assert G.has_edge(u, v), (u, v, names[j])
        E[u, v].add(names[j])
assert len(lookup) == sum(map(len, lines)) and set(E) == set(G.edges())
with open(prefix + ".edges.tsv", "w") as f:
    print("source", "target", "count", "supporting_contigs", sep="\t", file=f)
    for (a, b), c in sorted(E.items()):
        print(a, b, len(c), ",".join(sorted(c)), sep="\t", file=f)
print(
    "verified",
    prefix,
    len(lookup),
    len(G),
    len(E),
    nx.number_weakly_connected_components(G),
)
