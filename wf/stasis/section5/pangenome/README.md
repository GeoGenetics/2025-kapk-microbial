# Gene clusters and gene order in Methanoflorens

This workflow reproduces the gene-cluster track of Fig. 7D and the gene adjacencies of Extended Data Fig. 11 for the December revision. It uses the two native polished Kap København assemblies (bin_32 and bin_93) and 19 modern ingroup genomes. The outgroup used for molecular dating and the expanded assembly of bin_93 are excluded. All genome identifiers and input checksums are in [catalog.tsv](catalog.tsv).

## Reproduce the analysis

Run from a separate work directory with Nextflow and the programs below on PATH. The input archive contains a directory called `data` with the following files.

- `genomes/<tip>.fa` contains one FASTA per row of the catalogue, including the original contig order and headers. The `file_sha256` column identifies the exact input file. No reads or reference web services are required.
- `pangenomegraphengine.py` is the archived anvi’o source file. [engine.sha256](engine.sha256) identifies the file. The original source snapshot lacks a release tag, so we identify it by its checksum. Only use the matching file.

Download [Section5-graph-inputs.tar.gz](http://files.metagenomics.eu/2025-kapk-microbial-v3/Section5-graph-inputs.tar.gz). The sequences and upstream source are maintained separately from this repository. A public data accession has not yet been assigned.

```bash
WF=/absolute/path/to/2025-kapk-microbial/wf/stasis/section5/pangenome
tar -xzf Section5-graph-inputs.tar.gz
mkdir -p scratch
export TMPDIR="$PWD/scratch" NXF_TEMP="$PWD/scratch"
export NXF_OPTS="-Djava.io.tmpdir=$TMPDIR"
nextflow run "$WF/main.nf" --inputs "$PWD/data" --threads 14 --outdir "$PWD/results"
```

The tested software versions are Nextflow 26.04.6, Java 17, Python 3.12.3 with Biopython 1.86 and NetworkX 3.6.1, Prodigal 2.6.3, DIAMOND 2.2.5, MCL 22-282 and R 4.2.2. The R script uses base graphics. All programs run on CPU. Keep the Nextflow work directory to resume after an interruption with `-resume`.

To rebuild only the tables and drawing, use `--graph /absolute/path/to/graph` in place of `--inputs`. The BUILD process creates this directory. It must contain `focal.genes`, `U.mcl`, `U_1_1_3.genes.tsv` and `U_1_1_3.edges.tsv`. The same eight checksums apply to either entry point.

## What the outputs measure

1. Prodigal predicts genes in metagenomic mode. DIAMOND compares the predicted proteins with an E-value threshold of 10⁻⁵. We retain hits with a bit score at least half the lower self-alignment score. MCL uses percentage identity as the edge weight and inflation 2. The resulting protein clusters are the units counted in the ring.
2. [graph.py](graph.py) supplies those clusters, gene calls and similarity scores directly to the anvi’o PangenomeGraphEngine through a local adapter. It replaces the database readers and logging interface. It uses a locality window of 10, minimum line-pair support of 3, a top bucket of 1 and seed 42. The engine can assign members of a single protein cluster to different nodes based on their genomic neighbourhoods.
3. [summarise.py](summarise.py) joins the graph to the gene calls. For each bin_32 prediction, `ring.tsv` records its contig coordinates, cluster, node, component and number of distinct modern genomes with a member of its cluster. Each modern genome contributes at most once per cluster. An unobserved gene in an incomplete MAG is not evidence of biological absence.
4. The eight annotated bin_32 predictions in [mtr-annotations.tsv](mtr-annotations.tsv) identify the Mtr subunits. We require consecutive gene calls on one contig and direct graph support on that contig. `mtr-edges.tsv` retains individual adjacencies. `mtr-support.tsv` counts distinct modern MAGs per co-oriented adjacency. A14 is the sole modern assembly supporting the MtrA–MtrG connection. This observation alone cannot establish a deletion.
5. [mtr.R](mtr.R) draws the gene order and adds the codon counts from [mtr-codons.tsv](mtr-codons.tsv). The latter are supplied results of the separate cross-region codon comparison. The graph does not infer substitutions. The nucleotide identity tracks and the amino acid paths of Fig. 7E require their own alignments.

The published directory is `results/tables`. [expected.sha256](expected.sha256) checks the archived clustering, graph tables, membership, ring, Mtr adjacencies and support counts. Expected totals are 35,180 gene predictions, 13,504 nodes, 11,487 edges and 2,531 connected components. The 2,079 bin_32 predictions belong to 1,762 protein clusters. The PDF is a fresh rendering. Checksums cover the underlying tables rather than PDF metadata.

## Method and software attribution

Henoch, A. et al. [Synteny-aware microbial pangenome graphs reveal blueprints of genomic variation](https://doi.org/10.64898/2026.07.03.736256). bioRxiv (2026). See also the [reproducible workflow by Henoch and Eren](https://merenlab.org/data/undatipelagibacter-pangenome-graph/) and [anvi’o](https://github.com/merenlab/anvio). The Kap København analysis uses its own Methanoflorens panel and calls the engine directly. The Undatipelagibacter dataset is not an input.
