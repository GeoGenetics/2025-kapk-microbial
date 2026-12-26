# Functional profiling

Snakemake workflow that searches the reads against KEGG and CAZy (dbCAN) with MMseqs2 and summarises the hits by gene and pathway.

## Run

1. Edit the paths in `config/config.yaml`. They point to the working folders, the KEGG and dbCAN databases and the programs.
2. Make a sample table (TSV) with the columns `label` and `file`, and set its path in `sample_file_read`. `study_type` (`ancient` or `modern`) and `libprep` are optional.
3. From this folder, run:

```bash
snakemake --configfile config/config.yaml --use-conda -j 32
```

## Steps

| Step | Rules in `rules/` |
|---|---|
| Extend and dereplicate the reads | `read-extension`, `read-derep` |
| Search KEGG, filter the hits and estimate modules with anvi'o | `mmseqs-profile-kegg-reads*` |
| Search dbCAN and filter the hits | `mmseqs-profile-dbcan-reads*` |
| Repeat both searches with damaged reads only | `*-damaged*` |
| Predict genes with DART, search them and add damage | `agp-*` |

The `agp-*` rules hold the DART steps used in the paper. The `Snakefile` does not include them, so the command above does not run them.

The conda environments are in `envs/`. KEGG and dbCAN are not included.
