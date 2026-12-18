# Section 5 genome inputs

For the revised 22-tip tree and 291,931-site alignment, use the [BEAST2 clock and topology checks](dating/README.md). The [ESM-C comparison](esmc/README.md) evaluates modern protein sequences separately.

For the December Fig. 7D gene-cluster track and Extended Data Fig. 11, use the [21-genome pangenome workflow](pangenome/README.md). It starts from the native polished genomes and runs independently of the older clock alignment below.

This Nextflow DSL2 workflow targets the two sediment reconstructions in the 293,676-column clock alignment. O denotes the 381-contig 119_50 bin_32. U denotes the 489-contig partial bin_93 from the pooled S13, S16 and S17 long-extraction unmerged libraries.

Use a new work directory on shared storage. All examples assume an absolute path in WF and a staged input directory in INPUTS. Never run in the directory containing the source BAMs.

    export TMPDIR="$PWD/scratch"
    mkdir -p "$TMPDIR"
    export NXF_TEMP="$TMPDIR"
    export NXF_OPTS="-Djava.io.tmpdir=$TMPDIR"
    nextflow run "$WF/main.nf" --inputs "$INPUTS" --start verify
    nextflow run "$WF/main.nf" --inputs "$INPUTS" --start assigned --outdir "$PWD/polished"

## Start points

| Start | Files in INPUTS | Operation |
|---|---|---|
| verify | O.assembly.fa, U.assembly.fa, O.callable.fa, U.callable.fa | Check SHA-256 against the four frozen files. |
| assigned | O.assembly.fa, U.assembly.fa, 119_50.bam, S13.bam, S16.bam, S17.bam | Index the assigned BAMs locally. Run AMBER deconvolution and the archived C++ resolver. |
| unmerged | 3e3ce8e9f7.derep.fq.gz, 119_50.bam and S13.R1.fq.gz through S17.R2.fq.gz for the three libraries | Check unmerged compressed file hashes. Assemble each arm and remap the pooled arm. |
| raw | Same original FASTQ and BAM as above plus 24 lane files for the long arm | Recreate unmerged reads with fastp and fqdup before assembly. |

Use the raw lane names S13_L001_R1_001.fastq.gz through S13_L004_R2_001.fastq.gz and likewise for S16 and S17. Stage links with those names to the three libraries below, preserving both lane and mate numbers.

| ID | Long extraction library |
|---|---|
| S13 | LV7008957341-LV7005365903-LV3005887567_S13 |
| S16 | LV7008958387-LV7005365927-LV3005887585_S16 |
| S17 | LV7008958302-LV7005365935-LV3005887574_S17 |

## Reproduction boundaries

The 119_50 route uses the original archived dereplicated single-end assembly FASTQ. The original Bowtie2 run instead used 3e3ce8e9f7.derep.non.fq.gz. This workflow retains its assigned BAM and exact original partition as checkpoints. It does not reconstruct the historical raw preprocessing, reassignment or de novo 119_50 binning. An alternate three-seed consensus has 384 contigs and cannot substitute for this target. The two ID files define frozen memberships. Extracted FASTAs must match the archived sequence hashes. A new assembly with renumbered contigs will stop for reconciliation.

The long route keeps the unmerged mates only and pools S13, S16 and S17 in that order. The archived MEGAHIT 1.2.9 settings apply to both arms. Assembly uses 24 threads and 90% of available memory. Use exclusive hosts or enforced memory isolation. Reads map to the entire long assembly, with up to 1,000 placements and the longest contig as the insert ceiling. S16 uses the original eight ordered shards. Native GPU AMBER binning must reproduce the exact partition. Fragem reassignment uses 92% identity. The pair audit excludes inconsistent inserts before polishing. For the archived assigned route, supply already audited BAMs. Check their hashes using assigned.sha256.

Prepend a tool environment to PATH with MEGAHIT, Bowtie2 2.5.4, samtools, Python 3, a C++17 compiler and HTSlib development files. Export absolute executable paths in FASTP, FQDUP, AMBER_BIN, FRAGEM and AMBER_POLISH. Set MARKERS to the AMBER resource tree containing auxiliary/checkm_markers_only.hmm and scripts/checkm_ms/{archaea,bacteria}.ms. Set AMBER_LIB to the runtime library directory if needed. The two AMBER executables have different roles. The archived deconvolution executable has SHA-256 ba650b9cd010c441270531ff55a9aabc653048c2053aa0c62e25eae9283a6d37. Supply your site profile for CPU jobs. BIN requests one A100 on Slurm.

The original and pooled runs use the archived minimum MAPQ settings of 30 and 0 respectively. These different filters limit comparisons of yield. AMBER uses assigned alignments and the caller applies damage and oxidation modelling. The C++ resolver uses library evidence after deconvolution. Use callable.fa for inference. annotation.fa retains uncertain assembly bases for gene finding and must stay out of clocks. See recovered.tsv and assembly_retained.tsv.

## Checks and downstream handoff

The reference FASTAs were extracted from both archived whole assemblies and matched exactly. The assigned BAMs were replayed through bin/polish.sh and recover.cpp and both callable FASTAs matched byte for byte. The verify start ran on those four real FASTAs. The three execution routes also passed Nextflow graph tests with placeholder tasks, including ten mapping tasks for the raw route. A graph test does not execute the aligner or GPU binner. Use a disposable output directory for stub runs. A complete raw replay has not been demonstrated.

For direct terminal measurements, build profile.cpp with a C++17 compiler and pipe samtools view on one assigned BAM into the executable with the unpolished target FASTA and library ID as arguments. The script in the review bundle shows the position summaries. The separate ../revision workflow handles archived clock alignment and chain checks. Neither workflow infers a molecular age from damage.

## Paper selection

From the extracted Section-5-selection folder, use the following commands. The validation reads the two polished FASTAs, counts differences in the alignment and checks the relationship between the 64 external seeds and 32 XML starting configurations. It compares all age estimates and intervals with the independent R export. The figure script recomputes the matched pairs and plots all six panels from tables in the selection.

    Rscript validate.R
    Rscript plot-section5.R

The chaos profile uses HyperQueue for CPU tasks and Slurm for BIN. Use it with a configured shared work directory and available workers. For a graph-only test, use a local test config with a local BIN executor, -stub-run and a new dedicated --outdir. The stubs create empty files and must never be treated as results.

## Recruiting missing sequence from the pooled assembly

The raw and unmerged routes now run RECRUIT after the native partition is confirmed and the 119_50 guide has been polished. LONG_POOL combines the source sequences for exploratory analysis. The assigned-BAM and verification routes still work with only the native bin FASTAs. To reproduce recruitment without rebuilding the assemblies, stage these four inputs and use a new output directory.

| Staged filename | Source |
|---|---|
| O.callable.fa | Frozen AMBER-polished 119_50 guide |
| U.assembly.fa | Original 489-contig AMBER partition before polishing |
| pool.fa | Whole long-unmerged MEGAHIT co-assembly from S13, S16 and S17 |
| bin_confidence.tsv | AMBER assignment table from that same co-assembly |

    nextflow run "$WF/main.nf" --start recruit --inputs "$INPUTS" --outdir "$PWD/refinement"

This route requires MUMmer 4 (tested with nucmer 4.0.1), a C++17 compiler and R with Cairo. It runs on CPU. The assembly and target hashes, complete AMBER table, eligible contig lengths and exact membership of the native target are checked before results are accepted. The staged table used here has SHA-256 d61d9f2113351f913ec4268be11c2dfa35e9dc3d17eec198eb851183f2939050. A renumbered target is recognized from its membership.

The guide is used only to locate sequence. NUCMER runs with --maxmatch and default clustering on the pooled assembly. For each identity threshold (90%, 92%, 95%) alignments must cover at least 200 pairs of called bases. Delta indels and N calls are excluded from coverage. At each threshold the native reference coverage is recalculated first. A candidate must have one passing hit, cover at least 80% of its own length with called pairs and supply at least 200 additional reference positions without a competing passing hit. Contigs assigned to another bin are never included. Positions covered by more than one candidate count once. Uniqueness here is conditional on the guide and filters. It is not a taxonomic assignment. The 90% screen is the inclusive exploratory set. These are screening choices, distinct from the read identity filter.

The output directory recruitment contains one combined raw FASTA, KapK-Long-pool.exploratory.fa, and a single plot. The provenance table retains the original assignment for every contig. candidates.fa contains just the additions for auditing. candidates.tsv records the qualifying outside hits with novel coverage and reasons for exclusions. regions.tsv reports coverage per guide contig, summary.tsv repeats the complete calculation at each threshold and recruitment.sha256 identifies the inputs and intermediate files. The parallel aligner may reorder delta blocks. C++ sorts alignments before generating candidate files.

No bases from 119_50 enter the combined assembly. The combined set is unpolished and may include variants from related lineages or overlapping fragments. The screen selects on similarity to 119_50, so it cannot establish which reference is closer, estimate a rate or corroborate stasis independently. Keep the two frozen polished MAGs and the BEAST alignment unchanged. New linkage evidence, independent coverage, contamination and marker checks and a fresh polish would be needed before replacing a tree input.

### AMBER consensus review, 16 December

For an AMBER build that writes a native mixed-library decision log, the C++ exporter preserves every reported call and veto. It checks the pre-recovery sequence against flag 2048 and rejects unexplained edits. For earlier builds without these native files it retains the archived recovery procedure. The native run publishes strict.fa alongside callable.fa and the per-site mixed_library_recovery.tsv. The annotation copy contains assembly bases at unresolved sites and is used only for alignment or gene finding. Use the strict copy for the primary clock comparison and separately test the recovered copy.

The existing U checksum checks the historical native bin_93. U_review identifies the separately verified candidate with the interior-conflict correction. X_review identifies the expanded candidate containing 574 additional guide-selected contigs. To replay X, supply the already selected 1,063-contig assembly as target.fa with its own S13.bam, S16.bam and S17.bam, compile recover.cpp and run bin/polish.sh X followed by bin/check.sh X_review target.fa callable.fa. The three BAMs are the long-extraction unmerged libraries aligned to the source co-assembly and projected onto the candidate. Never substitute native-bin-only BAMs for this analysis. The expanded and native comparisons are separate sensitivity analyses.
