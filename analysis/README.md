# R Analysis Scripts

R scripts for Fernandez-Guerra et al. 2025. Run from the `analysis/` directory.

## Data

Use the [revision data manifest](../analysis/.scripts/ERDA.md) with the matching code. Download the [version 3 analysis files](http://files.metagenomics.eu/2025-kapk-microbial-v3/), including both checksum files and the licence, into one directory. The previous analysis files are hosted at files.metagenomics.eu as [v2 data](http://files.metagenomics.eu/2025-kapk-microbial-v2/data.tar.gz) and [v2 results](http://files.metagenomics.eu/2025-kapk-microbial-v2/results.tar.gz). The ERDA DOIs identify the [re-extraction reads](https://doi.org/n59w) and the [taxonomic database](https://doi.org/n6ks).

Start with a clean checkout. Set `ERDA` to the absolute path of the downloaded directory.

```bash
(cd "$ERDA" && sha256sum -c - && sha256sum -c SHA256SUMS) < .scripts/v3.sha256
tar -xzf "$ERDA/data.tar.gz"
tar -xzf "$ERDA/results.tar.gz"
sha256sum --quiet -c "$ERDA/community.sha256"
bash scripts/13--methanoflorens.sh unpack "$ERDA" revision
```

## Scripts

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
| `generate_mag_table.R` | Supplementary Table 19 for the two AMBER runs |
| `rerender_heatmap.R` | Functional heatmap figure |

Auxiliary scripts (simulations, benchmarks, sourcetracker curation) are in `scripts/extra/`.

## Reproduce the revision

Run `bash scripts/13--methanoflorens.sh all revision paper` for the [publication outputs](../wf/stasis/section5/publication/README.md). Use a new output directory. Scripts 01–12 use the community archives. Several write intermediates under `results/`, so work on a fresh extraction. Create a writable temporary directory and set `TMPDIR` before starting R.

The R table scripts write analysis tables under `results/tables/`. Script 12 produces workbooks 1–3 and 8. Run `generate_dart_tables.R` for workbooks 5–6 and `generate_mag_table.R` for workbook 7. The custom KEGG definitions in workbook 4 are supplied. The publication step reads the archived editorial workbooks separately and corrects S8 and regenerates S19 from the [two runs](../wf/binning/README.md).

## Bin quality

From `analysis/`, run `Rscript scripts/generate_mag_table.R ../wf/binning/catalogue.tsv results`.
This requires Python 3 and the R package openxlsx. The CheckM2 thresholds
are ≥50% completeness and <10% contamination, with ≥90% and <5% recorded
separately. Full MIMAG categories require additional criteria. Use the
assembly and bin identifiers together when joining tables.

## Helper libraries

- `libs/lib.R`: shared helper functions
- `libs/lib-vir.R`: virus-specific helper functions

## Requirements

R ≥ 4.2 with: tidyverse, phyloseq, ape, ggtree, openxlsx, janitor, ggpubr, phytools, microViz, biomformat, and related packages.
