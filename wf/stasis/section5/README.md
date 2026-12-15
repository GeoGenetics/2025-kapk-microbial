# Section 5 genome inputs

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
