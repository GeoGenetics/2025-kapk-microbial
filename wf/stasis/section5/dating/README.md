# December clock analysis for Table 6.1

Use the 22-tip alignment with 291,931 nucleotide positions. It includes bin_32 (original), native bin_93 (long_unmerged), 16 Alaskan MAGs, the curated Chersky sequence, two Tibetan Plateau genomes and outgroup GCA_963719035. The older 293,676-site panel belongs to an earlier analysis.

The input directory contains Uboth.fa, Uboth.treefile and BEAST2-22tips-local.zip. The archive contains XML, traces and trees for 64 chains along with model manifests and diagnostics. The input files are maintained separately from Git. Use Python 3.12 with NumPy and Biopython.

```bash
python3 dating/replay.py "$INPUTS" Clock.tsv
python3 dating/topology.py "$INPUTS"
```

The first command checks file and model digests, the recorded diagnostic flags and trace sampling. It discards the initial 20% of each trace, pools eight chains per mode and computes posterior medians, shortest empirical 95% intervals, paired branch-to-background rate ratios and probabilities of a younger bin_93. Ages are in millions of years. Rates are in units of 10⁻⁹ substitutions per site per year. The second command roots the IQ-TREE topology using the outgroup, checks the taxon sequences and starting tree of every XML and checks the clades in every sampled tree. Branch lengths are free to vary.

OL and L fix bin_32 at 1.92 Ma. OL estimates both terminal rates. L assigns bin_32 the background rate. F27 and F54 estimate both tip ages with separate terminal rates and upper age limits of 2.7 and 5.4 Ma. Each design has eight sequence-informed chains and eight prior-only chains. These scripts replay existing fits. They do not run the MCMC, recompute convergence diagnostics or test competing topologies.
