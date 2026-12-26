# Kap København microbial communities

Analysis code for Fernandez-Guerra et al., *Two-million-year-old microbial communities from the Kap København Formation in North Greenland*.

- **Browse the results:** [kapk.paleogenomics.eu](https://kapk.paleogenomics.eu)
- **Download the data:** [analysis files](https://files.paleogenomics.eu/2025-kapk-microbial-v4/) (about 2 GB, [contents](analysis/.scripts/DATA.md))
- **Raw reads:** European Nucleotide Archive, [PRJEB55522](https://www.ebi.ac.uk/ena/browser/view/PRJEB55522). The [re-extraction reads](https://doi.org/n59w) and the [taxonomic database](https://doi.org/n6ks) are on ERDA.

## Where to find each analysis

Scripts are in `analysis/scripts/` unless a path is given.

| Paper | Analysis | Code |
|---|---|---|
| Fig. 2 | Damaged and non-damaged taxa | `02--prepare-taxonomic-data.R`, `04--taxonomic-profiling.R` |
| Fig. 3 | Comparison with modern environments | `05--sourcetracker.R`, `06--taxonomic-mag-distribution.R` |
| Fig. 4B | Lipid biomarkers | `09--biomarkers.R` |
| Fig. 5 | Viruses | `08--virome-figures.R` |
| Fig. 6 | Carbon metabolism | `07--agp-functional.R`, `rerender_heatmap.R` |
| Fig. 7, Extended Data Fig. 10 | *Methanoflorens* genomes and molecular clocks | `13--methanoflorens.sh`, [`wf/stasis/`](wf/stasis/README.md) |
| Extended Data Fig. 3 | Extraction and library controls | `01--control-analysis.R` |
| Extended Data Fig. 4 | Damage threshold | `03--dmg-threshold-selection.R` |
| Extended Data Fig. 5 | Re-extractions | `11--reextractions.R` |
| Extended Data Figs. 6–9 | Tests on synthetic metagenomes | `extra/` |
| Supplementary Tables | Source tables | `12--summary-tables.R`, `generate_dart_tables.R`, `generate_mag_table.R` |

The scripts draw the panels of Figs. 1–6; the final figures were assembled in Affinity Designer.

The steps before these scripts are in `wf/`:

| Folder | What it does | Runs with |
|---|---|---|
| [`wf/analysis/taxonomy/`](wf/analysis/taxonomy/README.md) | Read processing, mapping, filtering and DNA damage | Snakemake |
| [`wf/analysis/function/`](wf/analysis/function/README.md) | Gene prediction and searches against KEGG and CAZy | Snakemake |
| [`wf/binning/`](wf/binning/README.md) | Quality of the genome bins | Python, CheckM2 |
| [`wf/stasis/`](wf/stasis/README.md) | Genome polishing, comparisons, pangenome and dating | Nextflow, Python, R |

## Reproduce Fig. 7 and the supplementary tables

Download the analysis files into one folder, set `DATA` to its full path and run:

```bash
git clone https://github.com/GeoGenetics/2025-kapk-microbial.git
cd 2025-kapk-microbial/analysis
(cd "$DATA" && sha256sum -c - && sha256sum -c SHA256SUMS) < .scripts/v4.sha256
bash scripts/13--methanoflorens.sh unpack "$DATA" revision
bash scripts/13--methanoflorens.sh all revision paper
```

The results are written to `paper/`. This starts from the stored BEAST2 chains and does not rerun BEAST2. The [publication README](wf/stasis/section5/publication/README.md) lists the software and disk space you need.

For the community analyses (scripts 01–12), follow the [analysis README](analysis/README.md).

## Software

- [DART](https://github.com/genomewalker/dart) v1.0.5: gene prediction in damaged reads
- [AMBER](https://github.com/genomewalker/amber) v1.1.0: binning of ancient genomes
- R 4.2, Python 3.12 and Snakemake 7 or later

## Citation

Fernandez-Guerra, A. et al. bioRxiv (2023). https://doi.org/10.1101/2023.06.10.544454

Questions and problems: [open an issue](https://github.com/GeoGenetics/2025-kapk-microbial/issues).
