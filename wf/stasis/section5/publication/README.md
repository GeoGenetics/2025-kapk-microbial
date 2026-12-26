# Figure 7 and supplementary material

Run the commands below from `analysis/` in a clean checkout. Follow the [download instructions](../../../../analysis/README.md) for the [analysis files](https://files.paleogenomics.eu/2025-kapk-microbial-v4/). Use a new directory for every output.

## Requirements

- Linux or macOS, Bash, GNU tar, gzip, GNU coreutils, fontconfig, pkg-config, libpng, a C++17 compiler and rsvg-convert (librsvg). The build was also checked on an Apple Silicon Mac; there one table differs from the Linux build in the 15th digit, and the comparison allows for that.
- Python 3.12 with the [tested package versions](requirements.txt) and PyMOL 3.1 for structure rendering.
- R 4.2.2 with Cairo, png, openxlsx and Arial. The tables use DejaVu Sans. Set `KAPK_TABLE_FONT` to an installed DejaVuSans.ttf if fontconfig cannot find it.
- Use `RSCRIPT`, `PYMOL_LIBS` and `PYMOL_LD` for installations outside the default search paths. Use a writable `TMPDIR`. Leave Python assertions enabled. Allow at least 12 GB of free space for the rebuilt results, in addition to the download and community data.

## Reproduce the results

```bash
export DATA=/path/to/download
export TMPDIR="$PWD/scratch"
mkdir -p "$TMPDIR"
bash scripts/13--methanoflorens.sh unpack "$DATA" revision
bash scripts/13--methanoflorens.sh all revision paper
```

The first command verifies the six revision archives against checksums in this repository. It checks the identities of the 21 genomes in the graph and figure, the clock tips, all 2,079 gene cluster counts and the Mtr adjacencies. The second runs the three publication steps. To run them individually, use a fresh destination per step.

| Step | Output relative to destination |
|------|--------------------------------|
| `estimates` | Clock.tsv, Rate-probability.tsv, contrasts.tsv, length-check.tsv and HyPhy-ESMC.tsv |
| `figure` | Figure-7.pdf and Figure-7.svg with the Logan sites in panel B; figure/proof with the PNG, legend, protein models and residue tables |
| `supplement` | supplement/Tables, Tables-formatted, Extended-Data, Supplementary-Figures, Supplementary-Data and Verification |
| `context` | Separate broad marker phylogeny for bin_32, with [additional dependencies](broad/README.md) |

Use `bash scripts/13--methanoflorens.sh verify revision` to repeat the input checks. Set `JOBS` to change the number of table workers. The supplement includes the 14 workbooks for Supplementary Tables 1–33, complete PDF and PNG copies of the 26 worksheets of Tables 1–24, inline tables, Extended Data Figs. 1–11 and Supplementary Fig. 6.1. `Tables` holds the workbooks the checks compare, and `Tables-formatted` the same workbooks in the shared style of the submission. [How each table and figure is made](revisions/README.md) says which are built from data, which are archived tables revised by a script, and which are final files only (Tables 25 and 31, and Figs. 1–6). The S8 correction and S19 replacement are documented in [the package note](package-note.txt).

## Scope

- [Dating](../dating/README.md) recalculates estimates from 64 stored BEAST2 chains and checks their topologies. The outgroup is omitted in panel A and retained in the complete tree. The clocks are not refitted.
- [Figure 7](structure/Legend.md) uses archived alignments, identity tables, gene clusters and model predictions. The renderer verifies model, residue and coordinate correspondence. See the [structure checks](palette/README.md). The [pangenome workflow](../pangenome/README.md) regenerates the cluster and adjacency tables from the 21 FASTAs in `revision/pangenome`. Use `revision/expected/graph` for comparison.
- [ESM-C](../esmc/README.md) and [HyPhy](../hyphy/README.md) use the saved feature projections and model outputs in `revision/analyses`. Absolute directory prefixes were removed from the HyPhy path metadata. The scripts compare states and statistics without running inference again.
- The [marker phylogeny](broad/Bin32.md) is optional. Its branch lengths are in amino acid substitutions per site. The dating alignment is separate.
- Raw reads, original BAMs, inference databases and GPU model weights are outside these archives. The [upstream reconstruction](../README.md) documents additional inputs and validation limits. The complete raw workflow has not been rerun as part of this release.

## Community tables

Extract the community archives as described in the [analysis README](../../../../analysis/README.md). The R scripts produce source tables. The publication workflow preserves the archived editorial formatting for the other tables and rebuilds S19 from the [two AMBER runs](../../../binning/README.md). To compare the R outputs with the published workbooks, run the following after the publication step.

```bash
Rscript scripts/12--summary-tables.R
Rscript scripts/generate_dart_tables.R
Rscript scripts/generate_mag_table.R
python3 ../wf/stasis/section5/publication/check_tables.py results/tables paper/supplement/Tables
```

The check compares all rows, including duplicates, after parsing numeric cells at 15 significant digits. Two tables differ from the R output by design: in S07, 50 compound names lose their formatting tags, and S18 gains the two group columns shown in Fig. 5. Both changes are made by `revisions/workbooks.py`. S4 prints NA where the R export leaves mapping quality empty. Its continuous measurements can differ by one unit in the last exported decimal place. The comparison reports exact differences and the maximum relative difference separately. Identifiers, counts and taxonomic labels must agree. S12 contains curated KEGG definitions supplied with the source workbooks. S10 and S11 use the manuscript threshold of D-max > 0.11. The unrounded empirical threshold in `results/damage/dmg_thresholds.tsv` is used in the separate MAG distribution analysis.

## Packaging

From the repository root, `bash analysis/.scripts/stage_release.sh COMMUNITY REVISION DESTINATION` creates a new directory with the two community archives, the six verified revision archives, the clock viewer and checksums. COMMUNITY contains data, results and manuscript/tables. REVISION contains the six pinned downloads. The script includes only the files in the manifest and performs no upload.
