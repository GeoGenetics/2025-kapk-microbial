# HyPhy and ESM-C comparisons

Use the HyPhy directory from HyPhy-results.zip and the original eco/contrasts.tsv from the ESM-C analysis. The latter includes the catalogue labels and residue structure annotations. Use Python 3.12 with Biopython, SciPy, NumPy and pandas.

```bash
python3 hyphy/compare.py "$INPUTS/HyPhy" "$INPUTS/eco/contrasts.tsv" HyPhy-ESMC.tsv
```

The check recalculates Benjamini–Hochberg adjustments from the 9 BUSTED and 1,974 FEL results, validates the stored tables and matches the comparisons to translated codons by protein and bin_32 position. FEL is a site test. BUSTED tests the gene, so a repeated gene q value does not represent multiple site tests. The ESM-C comparison is between two states in complete modern sequences. Its activation difference is not a measurement of biological activity. Catalogue labels describe general feature associations. Inspect the corresponding local structure before interpreting them.

Seven of eight consistent contrasts have both states in the HyPhy alignments. MtrH residue 67 was excluded. Its empty FEL fields represent missing data. At TyrRS position 210 the site maps to codon 146 in the filtered alignment, the boundary codon omitted from the exploratory partitioned analysis.

To regenerate the standalone HyPhy tables in a scratch directory with symlinks to the archived aln, results and direct directories, run summarise.py from that directory. The supplied archive contains the aligned codons and trees together with replay.py for fitting FEL, BUSTED and GARD using HyPhy 2.5.104.
