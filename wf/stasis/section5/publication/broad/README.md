# Broad archaeal marker phylogeny

This figure places the two Kap København MAGs and the 19 modern ingroup genomes in a wider sample. Its unit of branch length is substitutions per amino acid site. Use [the 22-tip nucleotide analysis](../../dating/README.md) for conditional ages. The nucleotide tree is read **only after** the broad tree is inferred. It cannot constrain the placement.

## Reproduction

Start in this directory with the [marker-phylogeny.tar.gz archive](https://files.paleogenomics.eu/2025-kapk-microbial-v4/marker-phylogeny.tar.gz). The archive contains genome FASTAs, profile HMMs, the panel manifest, the focal nucleotide tree and checksums. The manifest in this directory pins those inputs independently. Keep the staging path separate from the output. The driver requires a fresh output directory and Python assertions.

```bash
mkdir -p "$STAGE"
tar -xzf "$ARCHIVES/marker-phylogeny.tar.gz" -C "$STAGE"
bash run.sh "$STAGE/marker-phylogeny" "$STAGE/context" 12
```

Versions used were Python 3.12, Biopython 1.86, NumPy, Matplotlib 3.10.8 with DejaVu Sans, Prodigal 2.6.3, HMMER 3.4, MAFFT 7.526, BMGE 1.12 with Java, IQ-TREE 3.0.1 and FastTree 2.2.0 (double precision). Provide the executables on PATH as listed in run.sh. Use writable TMPDIR and MAFFT_TMPDIR locations. Use the same thread count to limit floating-point variation. The two tree methods report different measures of support.

To assemble the identical input archive contents from the original directories, use the optional command below. The focal directory must contain QC.tsv and genomes.list in matching order. Relative paths in genomes.list resolve against that directory. The old run supplies the 76 reference FASTAs and the profile names in its 38 nonempty partitions. No archived alignment or old KapK tip enters inference. The audit is independent of the rebuild.

```bash
python3 prepare_panel.py "$LEGACY" "$FOCAL" "$HMM_DIR" "$NUCLEOTIDE/Uboth.treefile" "$STAGE/regenerated"
python3 audit_legacy.py "$LEGACY" > "$STAGE/legacy-audit.tsv"
```

## Interpretation and checks

* The current input panel has precedence over five matching historical accessions. It includes the native polished bin_32 and bin_93, the 19 modern ingroup genomes and GCA963719035. The other 71 reference genomes yield 93 distinct input files. Equal trimmed marker sequences can occur in different assemblies. IQ-TREE keeps them.
* Predict genes for every genome with Prodigal in metagenomic mode. Convert each HMM to the same format, then use hmmsearch with a sequence E-value cutoff of 1e-10. Treat multiple hits to a profile and proteins shared across profiles as missing. Use whole predicted sequences, including partial predictions. MAFFT L-INS-i alignments must reproduce each source sequence on removal of gaps.
* After observing low occupancy in four profiles (0, 3, 11 and 18 genomes), require a single unambiguous hit in at least half the panel. This leaves 34 profiles. The cutoff was chosen from marker availability before fitting the tree. The first four count columns in coverage.tsv refer to all 38 profiles. The alignment comprises 8,003 positions before BMGE (BLOSUM30) and 5,588 after trimming. The per-tip percentage counts standard amino acids among those 5,588 positions. It does not estimate genome completeness.
* Fit LG+F+R10 in IQ-TREE with seed 1719, 1,000 SH-aLRT and 1,000 ultrafast bootstrap replicates. The inferred tree is unrooted. For display, bisect the edge separating the six external taxa listed in context_plot.py. Retain the original branch lengths and associate support with unrooted bipartitions. Display a dot if SH-aLRT ≥80 and UFBoot ≥95. The display root is a choice, not an estimate of ancestral direction.
* Run FastTree with LG and gamma on the full panel, after removing two genomes with fewer than half of sites called, and after also excluding the 14 genomes flagged by the composition test. These are approximate placement checks. The final exclusion removes the six display outgroups, so only unrooted group splits can be checked in that subset. Never interpret FastTree local support as a bootstrap percentage.
* Read figure/Support.tsv for the two nested focal groups and the external split. Compare expected and observed group sizes as well as support. Fields in figure/Focal-splits.tsv are unrooted splits after restriction to the 22 tips. The focal tree matches the digest in dating/inputs.sha256. Lack of agreement within a poorly resolved cluster is different from strong support for conflicting relationships.
* Resolution.tsv counts variable columns and columns with at least two residues each observed in at least two genomes. It reports both pairwise-available and complete columns. Marker-pairs.tsv uses only amino acids called in both genomes. Matched-sites.tsv compares each reference to both MAGs on the same three-way intersection. These are conserved markers, unsuitable for inferring genome-wide identity, direction of change or a younger age.
* Report the vector figure/Marker-tree.pdf or its 600 dpi PNG with its legend. Archive panel.tsv, coverage.tsv, marker-hits.tsv, marker-occupancy.tsv, blocks.tsv, trimmed.faa, broad.treefile, broad.iqtree, broad.log, broad.contree, checks/ and the figure tables. The --screen mode draws an explicitly labelled preliminary FastTree proof only.

## Internal disagreement

To reproduce the additional site-pattern diagnostic, supply the existing, checksummed 22-genome DNA alignment as an optional fourth argument to run.sh, or run the following command after the standard workflow.

```bash
python3 quartets.py "$STAGE/marker-phylogeny" "$STAGE/context" "$NUCLEOTIDE/Uboth.fa" "$STAGE/context/figure"
```

This is a post hoc examination of the single internal protein split meeting both support thresholds. The protein tree groups A09 with A06 (94.5/97) and the DNA tree groups A09 with A10 (95). For each remaining focal tip as the fourth member, count the three possible two-against-two patterns at positions called in all four genomes. With GCA963719035 as the fourth genome, 2, 1 and 1 amino acid positions support A09–A06, A09–A10 and A06–A10, respectively, among 3,602 called sites. The nucleotide counts are 25, 53 and 21 among 181,457 called sites. The two alignments have different loci and alphabets. The quartets reuse sites and are descriptive, not independent replicates or formal topology tests. They show how few positions distinguish the alternatives in this marker alignment.

Legend.md accompanies the archived ML result. Check the newly inferred supports and the focal split comparison before reusing it for another run.

The KapK-sites.tsv diagnostic records differences between the bins at mutually called positions and residues without a match among called modern ingroup genomes. Coordinates are one-based in trimmed.faa. Each reported column must map uniquely into concat.faa. Gaps and ambiguous residues are missing. The table does not assign ancestry, and a residue absent from the called genomes is not necessarily private to Kap København.
