# Functional profiling

Snakemake workflow that predicts genes in the reads with DART, searches them against KEGG, CAZy (dbCAN) and viral proteins, scores DNA damage per protein, and summarises the hits by gene and pathway. It also runs the earlier read-based MMseqs2 profiles.

## Run

1. Edit the paths in `config/config.yaml`. They point to the working folders, the KEGG and dbCAN databases and the programs.
2. Make a sample table (TSV) with the columns `label` and `file`, and set its path in `sample_file_read`. `study_type` (`ancient` or `modern`) and `libprep` are optional.
3. From this folder, run:

```bash
snakemake --configfile config/config.yaml --use-conda -j 32
```

To run only the DART steps, add `dart` at the end of the command.

`agp_bin` must point to the DART binary, and `vtml20_matrix` to the VTML20 matrix used for the protein search. The profiles of damaged reads (`*-damaged*` rules) read the damaged reads written by the taxonomy workflow (`read-dmg-rank/`); without them, set `get_dmg_reads: False`.

## Steps

| Step | Rules in `rules/` |
|---|---|
| Extend and dereplicate the reads | `read-extension`, `read-derep` |
| Search KEGG, filter the hits and estimate modules with anvi'o | `mmseqs-profile-kegg-reads*` |
| Search dbCAN and filter the hits | `mmseqs-profile-dbcan-reads*` |
| Repeat both searches with damaged reads only | `*-damaged*` |
| Predict genes with DART, search them, score damage and estimate modules | `agp-*` |

The conda environments are in `envs/`. DART, KEGG, dbCAN and the viral protein database are not included.
