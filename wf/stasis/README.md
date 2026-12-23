# Methanoflorens genome comparisons

Start with the [analysis files](../../analysis/.scripts/DATA.md). Use the [publication workflow](section5/publication/README.md) to reproduce results from the archived inputs.

| Analysis | Input | Workflow |
|----------|-------|----------|
| Assembly and polishing | Original 119_50 and pooled S13, S16 and S17 unmerged long-extraction reads | [Nextflow and AMBER](section5/README.md) |
| Sequence identity and variation | Two Kap København MAGs and 19 modern ingroup MAGs | [Fig. 7](section5/publication/README.md) |
| Gene clusters and Mtr gene order | Same 21 MAGs | [Pangenome](section5/pangenome/README.md) |
| Conditional chronogram | Same 21 MAGs plus the outgroup, 291,931 sites | [Clock estimates and topology](section5/dating/README.md) |
| Broader phylogenetic placement | 92 genomes including bin_32, with a separate 93-genome sensitivity analysis | [Marker phylogeny](section5/publication/broad/Bin32.md) |
| Exploratory protein comparisons | Modern protein sequences and codon alignments | [ESM-C](section5/esmc/README.md) and [HyPhy](section5/hyphy/README.md) |

The tree and comparisons use native polished assemblies. Fig. 7A reports CheckM2 estimates for the expanded bin_93. The caption identifies the distinction. The age of bin_32 is fixed at 1.92 Ma in the constrained models. The inferred age of bin_93 depends on the clock assumptions.
