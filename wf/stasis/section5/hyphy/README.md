# HyPhy and ESM-C comparisons

For the comparison use the HyPhy directory in the extracted analyses folder and the corrected Atlas layer-60 eco/contrasts.tsv from the ESM-C analysis. The latter includes the catalogue labels and residue structure annotations. Use Python 3.12 with Biopython, SciPy, NumPy and pandas.

```bash
python3 hyphy/compare.py "$INPUTS/HyPhy" "$INPUTS/eco/contrasts.tsv" HyPhy-ESMC.tsv
```

The check recalculates Benjamini–Hochberg adjustments from the 9 BUSTED and 1,974 FEL results, validates the stored tables and matches the comparisons to translated codons by protein and bin_32 position. FEL is a site test. BUSTED tests the gene, so a repeated gene q value does not represent multiple site tests. The ESM-C comparison is between two states in complete modern sequences. Its activation difference is not a measurement of biological activity. Catalogue labels describe general feature associations. Inspect the corresponding local structure before interpreting them.

Seven of eight consistent contrasts have both states in the HyPhy alignments. MtrH residue 67 was excluded. Its empty FEL fields represent missing data. At TyrRS position 210 the site maps to codon 146 in the filtered alignment, the boundary codon omitted from the exploratory partitioned analysis.

The full original fits and search logs are separate from the comparison archive. To regenerate the standalone HyPhy tables in a scratch directory with symlinks to the archived aln, results and direct directories, run summarise.py from that directory. The supplied archive contains the aligned codons and trees together with replay.py for fitting FEL, BUSTED and GARD using HyPhy 2.5.104.

The 9 BUSTED tests cover selected genes with amino acid variation, out of 11 examined. MtrE and MtrG have no amino acid variation in the retained alignment. The correction applies within the selected panel only. Absence of rejection cannot establish evolutionary stasis or rule out selection. All tests use all branches, so they cannot localize change to a particular age or lineage.

Run `python3 hyphy/validate.py "$GRAPH21" "$INPUTS/HyPhy"` with the original figure directory layout to verify 998 residue calls, 27,306 codons across tips and the unrooted splits of all 11 pruned trees. The check uses the panel key, genome FASTAs, membership and gene files, the focal positions in across/eco and the original 22-tip Uboth.treefile.

The sensitivity table reports post hoc fits at fixed alignment columns. Removing the two Tibetan tips leaves other incubations in the dataset. Collapsing identical sequences changes taxon sampling, and the error-sink model is a sensitivity test, not a diagnosis of sequencing error.

A second fit disabling reversible-model shortcut calculations retained the nine-gene conclusion. MtrC nominal P varied between 0.0242 and 0.2232 and MtrF between 0.2790 and 0.5000. The differences in maximized likelihoods indicate fit sensitivity. Both sets of results are retained. The smallest adjusted P was 0.0536 in the primary panel and 0.0540 in the sensitivity panel, both for TyrRS. Neither FEL correction (1,974 retained codons or 155 variable codons) detected a significant excess of nonsynonymous substitutions.
