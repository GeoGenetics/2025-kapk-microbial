# Taxonomic profiling

Snakemake workflow that maps the reads to the reference databases and measures DNA damage for each taxon.

## Run

1. Edit the paths in `config/config.yaml`. They point to the working folders, the reference databases and the programs.
2. Make a sample table (TSV) and set its path in `sample_file_read`.
3. From this folder, run:

```bash
snakemake --configfile config/config.yaml --use-conda -j 32
```

| Column in the sample table | |
|---|---|
| `label` | Sample name (required) |
| `file` | Read file (required) |
| `study_type` | `ancient` or `modern`; default `ancient` |
| `libprep` | Library type; default `double` |

## Steps

| Step | Rules in `rules/` | Output folder |
|---|---|---|
| Extend and dereplicate the reads | `read-extension`, `read-derep` | `read-extension/`, `read-derep/` |
| Map with Bowtie2 | `taxonomic-profiling-mapping` | `taxonomic-profiling-mapping/` |
| Filter the alignments with filterBAM | `taxonomic-profiling-filtering` | `taxonomic-profiling-filtering/` |
| Estimate damage with metaDMG | `metaDMG` | `taxonomic-profiling-dmg/` |
| Map damaged reads to genome catalogues | `get-damaged-reads`, `dmg-reads-*` | |
| Search viral proteins | `taxonomic-profiling-viruses-aa-*` | |

The conda environments are in `envs/`. The databases are not included; the main one is [on ERDA](https://doi.org/n6ks).
