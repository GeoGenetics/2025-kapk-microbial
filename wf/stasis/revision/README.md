# Reciprocal alignment and clock checks

Use this folder for the 293,676-site comparison of the original 119_50 genome (bin_32) with pooled long-extraction unmerged bin_93. The data bundle is separate from Git. The original paper workflow and older alignments remain in their historical directories.

## Compact check

Extract the companion KapK-clock-data.zip to a clean directory and locate the data folder containing files.tsv. From this directory run

    python3 verify.py /path/to/data

Python 3.9 or later is sufficient. The program verifies data hashes, all four sets of genome files and the alignment against all 64 XMLs. It checks the marker coordinates and chain sampling grids, discards the first fifth of each chain and recomputes median ages, shortest 95% sample intervals and age-order probabilities from the original logs. The age contrast is computed in paired draws. A positive gap means bin_93 is younger than 119_50. The output reports ages in Ma and probabilities as fractions. Invariant sites are retained.

## Diagnostics

To recompute the diagnostics and prior versus posterior comparisons, supply a new output directory on a system supporting Bash and symbolic links.

    bash replay.sh /path/to/data /path/to/new-output

This also runs the compact check. The tested environment uses Python 3.12 and R 4.2.2 with data.table, posterior and coda. Override the Python and Rscript executables through PYTHON and RSCRIPT if necessary. Each model uses eight data and eight matched prior-only seeds. The script runs the original R summaries on the full trace and per-state branch tables. It checks scalar convergence and the age-order event and writes event-specific flags for the other contrasts. Interpret an event only when its diagnostics pass. A constant binary indicator can have undefined diagnostics even if the corresponding continuous contrast is estimable.

## Model key

| Fit | 119_50 age | bin_93 age | Terminal rates |
|---|---|---|---|
| L | 1.92 Ma | 0–2.70 Ma | 119_50 shares the background rate |
| OL | 1.92 Ma | 0–2.70 Ma | Independent |
| F27 | 0–2.70 Ma | 0–2.70 Ma | Independent |
| F54 | 0–5.40 Ma | 0–5.40 Ma | Independent |

The dated trees are conditional on the fixed reciprocal topology and the clock and age priors. S17 is a re-extraction of the 119_50 specimen and contributes to bin_93. The free bounds are sensitivity tests. The fitted effective priors include topology and branch constraints. Neither run supplies an independent date for either genome.

## Evidence scope

The data archive includes the alignment, reference membership, both-site mask, four assemblies and variants, selected fragment tables, XMLs, seeds, traces, branch tables, diagnostics and median-height summary trees. The compact check starts from these inputs. It does not rebuild assemblies from FASTQs, repeat mapping, recalculate fragment lengths from BAMs, run BEAST, or regenerate summary trees from posterior tree samples. The companion audit files document upstream checks separately. Raw specimens and original tree streams are outside this compact archive.

## Data integrity

The tested archive is `KapK-clock-data.zip` with SHA-256 `d112c2234ca65abbaf45dc1a6612d43a06c5234f17b322793d501ee22baa7cca`. Its files.tsv lists the 432 included files and their SHA-256 values. The R replay reproduced every field in the saved fixed and free diagnostic and contrast tables with a numerical comparison tolerance of 10⁻⁸. The tested data archive has been staged locally for the authors. A public release location is pending.
