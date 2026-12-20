# Previous draft only

The three-run catalogue uses different identifiers. Do not mix it with the [revision inputs](../README.md).

## Original community catalogue

This Snakefile describes the original community analysis of 119_50. The 80 resolved bins have a separate numbering scheme from the two Figure 7 genomes.

The three AMBER binning jobs in array 14411530 record commit f2457459693de2fedd3d3bc40e7b9b0ff052f5ca. Each job logged an initial encoder seed of 42 and internal restart seeds of 862081050 and 713448392. The launcher at that commit, testing/run_winning.sh, specifies random seed 1006. The job output confirms the encoder seeds but does not print the random seed. Each invocation used three encoder restarts and 25 Leiden restarts. The three jobs yielded 55, 55 and 56 bins. Each yielded 11 high-quality bins. Equal counts do not guarantee identical membership.

The subsequent resolve job 14423209 combined the three run.abin files at bandwidth 0.2 with min-cobin-frac 0.667 and 25 restarts. The archived resolve log identifies the inputs. Its exact build commit is unrecorded. Use a compatible executable providing the bin and resolve subcommands. The environment and data paths in config.yaml are placeholders. Run Snakemake from this directory. The configuration is a reconstruction of the logged settings. It cannot guarantee byte-identical regeneration on a different build or GPU.
