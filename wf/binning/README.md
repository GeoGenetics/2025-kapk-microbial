# Binning in the Kap København revision

## Community catalogue (Supplementary Table 19)

This Snakefile describes the original community analysis of 119_50. The 80 resolved bins have a separate numbering scheme from the two Figure 7 genomes. The archived quality reports remain the source of the community table.

The three AMBER binning jobs in array 14411530 record commit f2457459693de2fedd3d3bc40e7b9b0ff052f5ca. Each job logged an initial encoder seed of 42 and internal restart seeds of 862081050 and 713448392. The launcher at that commit, testing/run_winning.sh, specifies random seed 1006. The job output confirms the encoder seeds but does not print the random seed. Each invocation used three encoder restarts and 25 Leiden restarts. The three jobs yielded 55, 55 and 56 bins. Each yielded 11 high-quality bins. Equal counts do not guarantee identical membership.

The subsequent resolve job 14423209 combined the three run.abin files at bandwidth 0.2 with min-cobin-frac 0.667 and 25 restarts. The archived resolve log identifies the inputs. Its exact build commit is unrecorded. Use a compatible executable providing the bin and resolve subcommands. The environment and data paths in config.yaml are placeholders. Run Snakemake from this directory. The configuration is a reconstruction of the logged settings. It cannot guarantee byte-identical regeneration on a different build or GPU.

## Figure 7

Use the [Section 5 workflow](../stasis/section5/README.md) for the two Methanoflorens MAGs. Both focal runs used AMBER's internal partition consensus and an edge penalty for discordant damage or tetranucleotide composition. The three-run community resolve step applies only to the community catalogue.

| Reconstruction | Assembly | AMBER bin commit | Encoder / random seed | Raw contigs | bp |
| --- | --- | --- | --- | ---: | ---: |
| Community bin_4 | 119_50 | f245745, then resolve | see above | 446 | 1,909,540 |
| Figure 7 bin_32 | same 119_50 | bd342d753a80863e8ba926703eb30ba7e081c55c | 42 / 1006 | 381 | 1,807,306 |
| Figure 7 bin_93 | S13, S16, S17 long-unmerged | ff49354e8cd6f768d084675298e4f9aa1e9aaced | 44 / 3141 | 489 | 866,507 |

The 119_50 assembly came from the archived MEGAHIT run of 31 October 2025. The three-seed validation of 1 December 2026 started from that assembly and its reassigned BAM. Its contig vote shared 377 identical contigs (1,798,124 bp) with the archived focal bin. That vote was a sensitivity analysis. The community bin_4 shares 335 identical contigs (1,695,839 bp) with the archived focal bin. Community bin_32 is bacterial and shares none.

The long co-assembly was built on 5 December 2026. After binning, the target was identified by the union of matching alignment spans on the original bin_32, requiring alignments of at least 500 bp and at least 97% identity. The two leading scores were 749,820 bp and 2,510 bp. This reference-guided identification matters when interpreting similarity. Jobs 24865686 and 24881415 produced byte-identical bin_93 sequences using the same seeds. The extended bin_93 is a separate recruitment sensitivity.

## Diagnostic control

The paired penalty-off and penalty-on runs at bd342d7 used the same assembly, mappings, seeds and other settings. Of the 27 contigs previously flagged as attracting anomalous mappings (51,836 bp), the corresponding bins contained 27 and zero, respectively. All four contigs underlying the focal protein panel were retained in both. The diagnostic targets that specific list. It does not measure all possible contamination. The final CheckM2 values use the common manuscript quality assessment, separate from the development comparison.
