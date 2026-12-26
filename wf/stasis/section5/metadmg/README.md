# Figure 7 genome authentication

Use the original 119_50 bin_32 and native long-unmerged bin_93. The MAGs are defined by the ID lists and assembly checksums one directory above. The original 119_50 library is distinct from a pooled short re-extraction. The community catalogue (Supplementary Table 19) uses a separate binning. Supplementary Table 26 lists the 21 tips, the rooting genome and the extended bin_93 quality check. The extended row uses the reported native plus 574 recruited contigs (1,280,548 bp) and the extended CheckM2 entry from Tree-order.tsv. It is excluded from all fits.

## Reproduction

Use an empty output path on writable scratch space. ASSIGNED is the Section 5 assigned input directory with O.assembly.fa, U.assembly.fa and four BAMs. REBUILT is the unpacked revision directory. It contains pangenome/genomes, expected/Tree-order.tsv, figure7/plot/QC.tsv and the extracted supplement-inputs/outputs/Section5-20261218/gene-contig-damage/Contig-damage.xlsx. Keep the two input directories read-only. Run from this directory.

    export AMBER_POLISH=/absolute/path/to/amber
    export METADMG_BIN=/absolute/path/to/metaDMG
    export METADMG_CPP=/absolute/path/to/metaDMG-cpp
    bash run.sh "$ASSIGNED" "$OUT"
    python3 report.py "$OUT" "$REBUILT" "$OUT/results"
    python3 tables.py "$OUT/results"

To rebuild Supplementary Table 26 directly from the released TSVs, extract Table-26-data.zip into a clean directory and run `python3 tables.py DIRECTORY`. The exporter checks the workbook by reading back every cell. The web repository uses `python3 scripts/export_authentication.py DIRECTORY` after this step.

The analysis used AMBER commit 7e3a55e29a3eac1c95540cee241c287a557d786e, SAMtools, Python with pysam, pandas, numpy, pyarrow, openpyxl and PyYAML, plus a separate Python 3.9 environment with metaDMG 0.38.0, numpyro 0.10.1 and jaxlib 0.4.20. The compatible metaDMG-cpp driver is tag 0.3 (1b89a63f4155d73abb209b72311ef51d55db4d65) with HTSlib 1.20. An archive build may print 0.2. The historical taxonomic analysis used the same Bayesian setting and number of positions. Its exact backend build is unverified. Run Python with assertions enabled. Use AMBER_THREADS and FIT_THREADS to adjust threads per concurrent AMBER run and per local metaDMG fit. Logs are retained by case.

## Interpretation

AMBER is the primary analysis. The multi-BAM manifest retains S13, S16 and S17 as separate libraries with a shared genotype. Outer-end observations use an independent estimate of the reference from read interiors. Counts sum across the three libraries before division. Ranks 11–15 give an internal control. The original and long libraries have different mapping and eligibility filters. The assigned alignments use ZP ≥0.9 and MAPQ ≥30 for the original library and ≥0 for the long libraries. The 25-position profiles are checked against the web plots, and the genome counts against the prior control workbook.

The library model uses the alignment profile against the assembly at 15 positions. AMBER fits separate beta-binomial decay curves with mean baseline + amplitude × exp(−lambda × distance), starting at distance zero. The nominal bounds use the software's amplitude SE. The initial fitted damage model is held fixed during deconvolution. The held-out genotype calibration and the primary observed fractions are distinct from these alignment-based parameters. The high-amplitude classifier requires lambda > 0.3. The long libraries have lambda 0.3 and class Uncertain. No pooled class or age is inferred. The per-contig counts in 26e are checked against the fitted profile inputs. S17 lacks k119_227342 in its BAM sequence dictionary.

The sensitivity analysis uses primary assigned alignments against the unpolished assembly. Exclude unmapped, secondary, supplementary, duplicate-flagged and QC-failed records and reads shorter than 10 bases. Verify MD and NM tags by SAMtools calmd. Direct global and local modes use 35 positions with no extra identity, ZP or MAPQ filter. LCA-specific weight and similarity settings do not reassign the reads. The count unit is an alignment. Each local count table must sum to the corresponding global counts at every rank. Bayesian results may differ slightly on rerun.

The two-ended reference is the original merged library. The 5′ sensitivity retains both mates of unmerged pairs and uses only the 5′ end of each aligned read. The separate two-ended fit for unmerged pairs includes internal ends and is a diagnostic only. The workbook leaves its threshold field blank. The original taxonomic criteria applied as a sensitivity are Dmax ≥ 0.11, significance > 2 and ≥ 134 reads. Failure to pass does not establish a modern origin.
