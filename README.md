# Kap København 2-million-year-old microbial communities

Analysis code and workflows for Fernandez-Guerra et al. 2025 — ancient metagenomics of the Kap København Formation, Greenland.

## Revision analyses

Use the [Methanoflorens workflow](wf/stasis/README.md) for Fig. 7, Extended Data Figs. 10–11 and the supplementary tables. The conditional clock analysis uses 22 genomes and 291,931 nucleotide positions.

## Repository structure

```
.
├── analysis/
│   ├── scripts/          # Community analyses and figure scripts (01–13)
│   │   └── extra/        # Auxiliary scripts (simulations, benchmarks, sourcetracker curation)
│   ├── libs/             # Shared R helper functions
│   └── .scripts/         # Packaging utilities (stage_erda.sh)
└── wf/
    ├── analysis/
    │   ├── function/     # DART/AGP functional profiling pipeline (KEGG + CAZy)
    │   └── taxonomy/     # Taxonomic profiling + metaDMG authentication pipeline
    ├── binning/          # MAG binning quality assessment (CheckM2, GUNC, GTDB-Tk)
    └── stasis/           # Methanoflorens genomics, conditional dating and figures
```

## Data

Use the [revision data manifest](analysis/.scripts/ERDA.md) with the matching code. Download the [version 3 analysis files](http://files.metagenomics.eu/2025-kapk-microbial-v3/), including both checksum files and the licence, into one directory. The previous analysis files are hosted at files.metagenomics.eu as [v2 data](http://files.metagenomics.eu/2025-kapk-microbial-v2/data.tar.gz) and [v2 results](http://files.metagenomics.eu/2025-kapk-microbial-v2/results.tar.gz). The ERDA DOIs identify the [re-extraction reads](https://doi.org/n59w) and the [taxonomic database](https://doi.org/n6ks).

Start with a clean checkout. Set `ERDA` to the absolute path of the downloaded directory.

```bash
cd analysis
(cd "$ERDA" && sha256sum -c - && sha256sum -c SHA256SUMS) < .scripts/v3.sha256
tar -xzf "$ERDA/data.tar.gz"
tar -xzf "$ERDA/results.tar.gz"
sha256sum --quiet -c "$ERDA/community.sha256"
bash scripts/13--methanoflorens.sh unpack "$ERDA" revision
```

The taxonomic database used for profiling is available at: https://doi.org/n6ks

## Analysis scripts

Run from the `analysis/` directory in order:

| Script | Description |
|--------|-------------|
| `01--control-analysis.R` | Control sample QC |
| `02--prepare-taxonomic-data.R` | Taxonomic data processing |
| `03--dmg-threshold-selection.R` | Damage threshold selection |
| `04--taxonomic-profiling.R` | Main taxonomic profiling |
| `05--sourcetracker.R` | Source tracking |
| `06--taxonomic-mag-distribution.R` | MAG distribution analysis |
| `07--agp-functional.R` | DART/AGP functional profiling (KEGG + CAZy) |
| `08--virome-figures.R` | Viral community analysis |
| `09--biomarkers.R` | Lipid biomarker analysis |
| `10--briggs.R` | Briggs damage pattern analysis |
| `11--reextractions.R` | Re-extraction comparison |
| `12--summary-tables.R` | Source tables for S1–S11 and S20–S24 |
| `13--methanoflorens.sh` | Methanoflorens comparisons, clock estimates, Fig. 7 and supplementary material |
| `generate_dart_tables.R` | DART supplementary tables |
| `generate_mag_table.R` | MAG quality table |
| `rerender_heatmap.R` | Functional heatmap figure |

## Workflows

The community workflows use Snakemake and conda. The genome and pangenome workflows use Nextflow DSL2. Set the input, database and software paths in the corresponding configuration before running.

### Taxonomic profiling (`wf/analysis/taxonomy/`)
Read preprocessing, mapping to the hires taxonomic database, filterBAM filtering, and metaDMG damage authentication.

### Functional profiling — DART/AGP (`wf/analysis/function/`)
DART gene prediction on ancient reads, MMseqs2 search against KEGG/CAZy databases, damage annotation via AGP, and per-sample aggregation.

### MAG quality assessment (`wf/binning/`)
The [bin catalogue](wf/binning/README.md) verifies all 53 bins from 119_50 and 132 from the pooled long-unmerged assembly, then joins CheckM2 estimates and AMBER damage measurements by run and bin identifier.

### Methanoflorens (`wf/stasis/`)
The [revision workflow](wf/stasis/README.md) compares the original and long-extraction genomes with modern relatives. The [publication scripts](wf/stasis/section5/publication/README.md) reproduce the figures and tables from frozen inputs.

## Requirements

- R ≥ 4.2 with tidyverse, phyloseq, ape, ggtree, openxlsx, and related packages
- Snakemake ≥ 7.0, conda/mamba
- DART/AGP (see [DART repository](https://github.com/genomewalker/damage-aware-read-tagger))

## Citation

Fernandez-Guerra et al. 2025. https://doi.org/10.1101/2023.06.10.544454

## Contact

For questions or issues, please open an issue in this repository.
