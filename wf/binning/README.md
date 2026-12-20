# Whole-assembly binning

The revision uses two AMBER runs. Both grouped all contigs at least
1,001 bp long in their respective assemblies. We identified the
*Methanoflorens* bin after clustering. Each run has its own numbering
scheme. Use the collection and bin name together.

| Collection | AMBER revision | Encoder / random seed | Eligible contigs | Assigned contigs | Bins | Figure 7 |
| --- | --- | --- | ---: | ---: | ---: | --- |
| `119_50` | `bd342d753a80863e8ba926703eb30ba7e081c55c` | 42 / 1006 | 28,162 | 25,679 | 53 | `bin_32` |
| `long_unmerged` | `ff49354e8cd6f768d084675298e4f9aa1e9aaced` | 44 / 3141 | 92,537 | 76,189 | 132 | `bin_93` |

Both runs used internal encoder restarts and the edge mismatch penalty.
Neither used `amber resolve`. The 119_50 run used one archived reassigned
BAM. Its header records Bowtie2 but does not identify the reassignment
program. For the long-unmerged co-assembly, three BAMs supplied mapped
primary records from S13, S16 and S17 (`samtools view -b -F 2308`).
A primary record can represent a read with multiple reported placements.
The two collections overlap in sediment provenance. Their 185 bins are
not a count of distinct populations.

## Verify the archived bins and assess quality

Use Python 3.11 or later, the two complete unpolished AMBER output
directories and [CheckM2 1.1.0](envs/checkm2.yaml) with its reference
database configured. Each AMBER directory must contain `bin_*.fa`,
`bin_stats.tsv` and `damage_per_bin.tsv`. Use a fresh working directory
and a short, writable scratch path for `TMPDIR`.

```bash
# Set WF to this directory, ORIGINAL and LONG to the AMBER directories.
python3 "$WF/catalogue.py" --original "$ORIGINAL" --long-unmerged "$LONG" \
  --stage genomes
checkm2 predict -i genomes -x fa -o qc --allmodels --threads 24
python3 "$WF/catalogue.py" --original "$ORIGINAL" --long-unmerged "$LONG" \
  --report qc/quality_report.tsv --output bins-quality.tsv
```

The [manifest](bins.tsv) records the FASTA checksum and dimensions of
every bin. The script checks the inputs before creating uniquely named
links and requires one CheckM2 record per bin. It reports both completeness
estimates and uses the model selected by CheckM2. The thresholds are
≥50% completeness with <10% contamination and ≥90% with <5%, respectively.
The first count includes the second. These thresholds alone do not confer
a MIMAG quality designation.

The `AMBER_` fields come from `damage_per_bin.tsv` at binning time.
Use the separate [Section 5 workflow](../stasis/section5/README.md) for
polishing, independent damage measurements and the genome comparisons.
The [earlier workflow](historical/) is retained only for provenance.

## Classification and supplementary table

[The publication table](catalogue.tsv) contains the 185 original bin records.
Use the archived values for an exact graphical replay. In a new analysis
assess both assemblies in a single CheckM2 batch. Small numerical differences
can occur when the input batch changes. The selected model, both predictions
and the contig and sequence counts are retained for each bin.

| Assembly | Bins | ≥50% complete and <10% contamination | ≥90% complete and <5% contamination |
| --- | ---: | ---: | ---: |
| 119_50 | 53 | 20 | 9 |
| Pooled long unmerged | 132 | 64 | 32 |

The following commands select the 84 bins in the first threshold group.
Run the two classifiers in their respective environments, with GTDB release
226 and the GUNC proGenomes 2.1 DIAMOND database. Set `GTDBTK_DATA_PATH`
and `GUNC_DB` to their local paths. Preserve the GTDB-Tk `align/` directory to report insufficient alignment coverage. The two classification jobs are independent.

```bash
python3 "$WF/annotate.py" bins-quality.tsv qc/quality_report.tsv \
  provisional.tsv --stage selected --genomes genomes
mkdir -p taxonomy/gunc
gtdbtk classify_wf --genome_dir selected --out_dir taxonomy/gtdbtk \
  --extension fa --cpus 24 --pplacer_cpus 16 --skip_ani_screen
gunc run --input_dir selected --out_dir taxonomy/gunc --db_file "$GUNC_DB" --threads 20
python3 "$WF/annotate.py" bins-quality.tsv qc/quality_report.tsv \
  catalogue.tsv --taxonomy taxonomy
Rscript "$WF/../../analysis/scripts/generate_mag_table.R" catalogue.tsv results
```

The result is `results/tables/sup_table_7.xlsx` (Supplementary Table 19).
The archived workbook is never edited. Figure 7 and Table 26 take the
native-bin quality values from the same catalogue. Panel A retains a separate
estimate for the expanded co-assembly bin. That sensitivity analysis does
not add another bin to this catalogue.

## Comparison on the 119_50 assembly

[Replicate counts](benchmark.tsv) use the same 28,162 contigs of at least
1,001 bp in each of five COMEBin and three SemiBin2 runs. Each run used
`mapped.reassigned.bam`. The temporary BAM copy used by COMEBin has no
archived checksum. CheckM2 1.1.0 selected the completeness model for each
bin. The two thresholds are defined above.

## Repeating quality estimates

[All bins](checkm2.tsv) were assessed together. The [pair-only
control](checkm2-pair-only.tsv) used the same two FASTAs, database,
CheckM2 version and model-selection rule with eight threads. In that run,
bin_32 had 93.75% completeness and 1.73% contamination, compared with
93.75% and 1.70% in the catalogue. For bin_93 the corresponding values
were 57.54% and 0% compared with 57.44% and 0%. Both runs selected the
General model for both bins. The experiment changes batch composition
and thread count together, so it cannot identify the cause of the small
differences. Neither bin crosses a threshold.

### Which COMEBin output was assessed?

The original CheckM2 files in the five run directories describe 23
intermediate clusters per run. Use the final Leiden solutions instead.
[The manifest](comebin-inputs.tsv) covers 69, 58, 45, 66 and 70 FASTAs
in replicate order. The [new CheckM2 report](comebin-checkm2.tsv) scores
all 308 in one batch. To reproduce this comparison in an empty directory,
set `ABLATION` to the directory containing the `comebin` run folder.

```bash
python3 "$WF/check_final.py" "$ABLATION" --stage genomes
cmp final-inputs.tsv "$WF/comebin-inputs.tsv"
checkm2 predict --allmodels -i genomes -x fa -o qc --threads 24
python3 "$WF/check_final.py" "$ABLATION" --report qc/quality_report.tsv
```

The run logs identify the selected maps. The script compares the actual
contig sets with both the selected maps and `comebin_res.tsv` and checks
the dimensions of the bins against CheckM2. COMEBin yielded 19–20 bins
at the lower threshold, including 6–9 at the higher threshold. The best
run equalled AMBER at both thresholds.

### Comparing the final partitions

Set `ASSEMBLY` and `BAM` to the 119_50 assembly and reassigned alignments,
and `AMBER` to the output directory containing `bin_32.fa` and
`smiley_plot_rates.tsv`. Use the staged COMEBin FASTAs from the preceding
step. Run SemiBin2 2.2.1 with the same minimum contig length.

```bash
for seed in 1 2 3; do
    mkdir -p "rep$seed"
    SemiBin2 single_easy_bin --input-fasta "$ASSEMBLY" --input-bam "$BAM" \
      --output "rep$seed/bins" --threads 16 --random-seed "$seed" \
      --self-supervised --min-len 1001 --engine gpu
done
python3 "$WF/compare_bins.py" comparison stage --assembly "$ASSEMBLY" \
  --amber "$AMBER" --semi . --comebin genomes
python3 "$WF/compare_bins.py" comparison assess \
  --comebin_qc "$WF/comebin-checkm2.tsv" --semibin_qc "$WF/semibin2-checkm2.tsv"
python3 "$WF/compare_bins.py" comparison summarize
cmp comparison/benchmark.tsv "$WF/benchmark.tsv"
cmp comparison/119_50-overlap.tsv "$WF/119_50-overlap.tsv"
```

The archived reports apply to the original partitions. To score new
partitions, run CheckM2 with `--allmodels` separately on the staged COMEBin
genomes and on the `semi*` FASTAs from `comparison/genomes`. Preserve the
FASTA names and pass the new reports to `assess`.

[Closest bins](119_50-overlap.tsv) share the most assembled bases with
bin_32 in each partition. The comparison checks each contig sequence
against the source assembly. `low_both` counts contigs with 5′ C→T and
3′ G→A frequencies below the respective minima in bin_32. These counts
describe terminal substitutions and cannot establish contamination.

To include taxonomy, classify `comparison/eligible` with GTDB-Tk and GUNC as
above. Use a separate output directory for these comparator bins.

```bash
python3 "$WF/compare_bins.py" comparison report --gtdb comparator-taxonomy/gtdbtk \
  --gunc comparator-taxonomy/gunc/GUNC.progenomes_2.1.maxCSS_level.tsv
```
