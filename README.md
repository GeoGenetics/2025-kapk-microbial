# Kap København 2-million-year-old microbial communities

Code and workflows for Fernandez-Guerra et al., the ancient metagenomics of the Kap København Formation in North Greenland. With the [analysis files](https://files.paleogenomics.eu/2025-kapk-microbial-v4/), they rebuild the community analyses, Fig. 7, Extended Data Figs. 10–11 and the supplementary tables.

## Repository layout

```
.
├── analysis/
│   ├── scripts/          # Community analyses and figure scripts (01–13)
│   │   └── extra/        # Simulations, benchmarks and SourceTracker curation
│   ├── libs/             # Shared R helper functions
│   └── .scripts/         # Release packaging (stage_release.sh) and the download README
└── wf/
    ├── analysis/
    │   ├── function/     # DART gene prediction and functional profiling (KEGG, CAZy)
    │   └── taxonomy/     # Taxonomic profiling and metaDMG damage authentication
    ├── binning/          # MAG quality (CheckM2, GUNC, GTDB-Tk)
    └── stasis/           # Methanoflorens genomes, clock dating and Fig. 7
```

## Data

Download the [analysis files](https://files.paleogenomics.eu/2025-kapk-microbial-v4/) into one directory. The [download README](analysis/.scripts/DATA.md) says what each archive contains. The [re-extraction reads](https://doi.org/n59w) and the [taxonomic database](https://doi.org/n6ks) are archived separately on ERDA.

Start with a clean checkout and set `DATA` to the absolute path of the download directory:

```bash
cd analysis
(cd "$DATA" && sha256sum -c - && sha256sum -c SHA256SUMS) < .scripts/v4.sha256
tar -xzf "$DATA/community-data.tar.gz"
tar -xzf "$DATA/community-results.tar.gz"
sha256sum --quiet -c "$DATA/community.sha256"
bash scripts/13--methanoflorens.sh unpack "$DATA" revision
```

## Analysis scripts

Run these from `analysis/`, in order:

| Script | What it does |
|--------|--------------|
| `01--control-analysis.R` | Checks the extraction and library controls |
| `02--prepare-taxonomic-data.R` | Prepares the taxonomic profiles |
| `03--dmg-threshold-selection.R` | Chooses the damage threshold |
| `04--taxonomic-profiling.R` | Taxonomic profiles of the communities |
| `05--sourcetracker.R` | Source tracking |
| `06--taxonomic-mag-distribution.R` | Distribution of the MAGs across samples |
| `07--agp-functional.R` | Functional profiles from DART (KEGG, CAZy) |
| `08--virome-figures.R` | Viral community |
| `09--biomarkers.R` | Lipid biomarkers |
| `10--briggs.R` | Damage patterns (Briggs model) |
| `11--reextractions.R` | Comparison with the re-extractions |
| `12--summary-tables.R` | Source tables for Supplementary Tables 1–11 and 20–24 |
| `13--methanoflorens.sh` | Methanoflorens comparisons, clock estimates, Fig. 7 and the supplementary material |
| `generate_dart_tables.R` | DART supplementary tables |
| `generate_mag_table.R` | MAG quality table (Supplementary Table 19) |
| `rerender_heatmap.R` | Functional heatmap |

[analysis/README.md](analysis/README.md) explains how to rebuild everything and how to compare the result with the published workbooks.

## Workflows

The community workflows use Snakemake and conda. The genome and pangenome workflows use Nextflow DSL2. Set the input, database and software paths in each configuration before running.

- **Taxonomic profiling** (`wf/analysis/taxonomy/`): read preprocessing, mapping to the taxonomic database, filtering with filterBAM and damage authentication with metaDMG.
- **Functional profiling** (`wf/analysis/function/`): gene prediction on ancient reads with [DART](https://github.com/genomewalker/dart), MMseqs2 searches against KEGG and CAZy, damage annotation and per-sample summaries.
- **MAG quality** (`wf/binning/`): the [bin catalogue](wf/binning/README.md) checks all 53 bins from 119_50 and 132 from the pooled long-unmerged assembly, then joins the CheckM2 estimates and AMBER damage measurements by run and bin.
- **Methanoflorens** (`wf/stasis/`): the [genome comparisons](wf/stasis/README.md) compare the original and long-extraction genomes with modern relatives. The [publication scripts](wf/stasis/section5/publication/README.md) rebuild the figures and tables from the archived inputs.

## Requirements

- R 4.2 with tidyverse, phyloseq, ape, ggtree, openxlsx and the other packages loaded in the scripts
- Snakemake 7 or later, with conda or mamba
- [DART](https://github.com/genomewalker/dart) v1.0.5 and [AMBER](https://github.com/genomewalker/amber) v1.1.0
- For Fig. 7 and the supplementary material: Python 3.12, PyMOL 3.1 and R 4.2.2 with Cairo (see the [publication README](wf/stasis/section5/publication/README.md))

## Citation

Fernandez-Guerra et al. bioRxiv (2023). https://doi.org/10.1101/2023.06.10.544454

## Contact

Please open an issue in this repository.
