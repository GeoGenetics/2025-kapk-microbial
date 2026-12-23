# How each table and figure is made

The supplement and figure steps build everything below from the release archives. This page says, for each item, how much of it a script makes and what is archived as it is. "Archive" means `table-revisions.tar.gz` unless another archive is named.

## Built by code from data

- **Supplementary Tables 1–24.** The R scripts in `analysis/scripts` make the source tables from the community data. The supplement step formats them, and `check_tables.py` compares the two cell by cell.
- **S7, S9b and S18b.** `workbooks.py` builds them from the community results, after the supplement step has formatted Tables 1, 2 and 6. S9b comes from the decOM output, S18b from the viral reference table and the ecosystem rules of `08--virome-figures.R`. For S7 it renames the title and two column headers and removes formatting tags from 50 compound names; the values are those of the R output.
- **S19.** `generate_mag_table.R` builds it from the bin catalogue.
- **Table 30, lower section.** `dating/replay.py` computes the probability of a slower bin_32 rate from the same 64 BEAST2 chains as the clock estimates, and `table30.py` writes it into the table.
- **Table 33.** `rna-length/run/summarize2.py` recounts the matching read pairs from the per-run results, the count is compared with the archived summary, and `rna-length/table33.py` builds the table, including the number of sequences searched and the GTDB genera.
- **Figure 7.** The R and PyMOL code in `plot/` draws all panels. Panel B has two inputs: `map-sites.tsv` for the MAG sites and their outer rings, and the 115 Logan runs marked "Shown in Fig. 7B" in Table 32, which `plot/logan_sites.py` groups into 36 sites. The PDF is converted from the SVG with rsvg-convert, as the submitted file was.

## Archived table, revised by a script

Tables 26, 27–29 and 32 had no script before 22 December 2026. The archive holds them as of that day (`tables-20261222/`), and `damage_logan.py` revises them from archived counts and sample metadata. `check_workbooks.py` checks that only the intended cells changed and that each new value matches its source.

## Built from archived results, without rerunning the search

- **Table 33.** The search of the five Toolik metatranscriptomes and of the GTDB r226 archaeal genomes (`rna-length/run/run.sh`, `scan.cpp` and `gtdb.py`) needs the raw reads and the GTDB database. The archive keeps what these searches wrote, and the build starts from there.
- **Table 30, upper section.** It holds the clock estimates, which `replay.py` recomputes and compares with the archived table.

## Final files only

- **Tables 25 and 31** have no script and are copied from `final/`.
- **Figures 1–6 and most supplementary figures** were assembled in Affinity Designer from R panels. They are not rebuilt here.
