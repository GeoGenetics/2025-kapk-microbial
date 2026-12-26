# Primary-genome placement and source habitats

Use this standalone supplementary figure to show the genomic context of bin_32, the more complete Kap København MAG. The separate analysis including both Kap København genomes remains a sensitivity comparison. The focal nucleotide chronogram and its calibration are unchanged.

Run the following commands in the repository's wf/stasis/section5/publication/broad directory with the marker-phylogeny archive prepared as described in README.md. PyMuPDF and Pillow are needed for the final PDF and PNG checks.

```bash
bash bin32.sh "$STAGE/marker-phylogeny" "$STAGE/run92" 6
python3 package_bin32.py "$STAGE/run92" "$STAGE/primary-phylogeny"
(cd "$STAGE/primary-phylogeny" && sha256sum --quiet -c SHA256SUMS)
```

The driver excludes bin_93 before prediction, marker selection, alignment, trimming and inference. Apart from this exclusion, the 92 genomes retain the same FASTA digests as the 93-genome run. A single unambiguous hit is required in at least 46 of the 92 genomes per marker. After excluding profiles present in 0, 3, 11 and 17 genomes, the remaining 34 alignments contribute 7,974 columns before BMGE and 5,634 after trimming. The untrimmed coordinates in blocks.tsv should not be used directly on the trimmed alignment.

The 92-tip tree uses the same model, support tests and display root as the broader sensitivity analysis. The FastTree checks retain 92 genomes, 90 after excluding A15 and GCA964355295 for low coverage, and 76 after also excluding the 14 composition outliers. The last check excludes the six external references and can assess only unrooted group splits. The main tree uses all 92 genomes. Support in the IQ-TREE rows is SH-aLRT percentage followed by ultrafast bootstrap percentage. Support in the other rows is FastTree local support. For the internal comparison, restrict each unrooted tree to the same 21 tips (including the focal outgroup). Multiple original nucleotide branches that project to one split retain their original values, without averaging.

## Interpreting the source labels

biomes.tsv contains the labels and their source descriptions. Metadata were joined after inference and played no role in the tree search. The 19 contemporary ingroup records come from the focal BioSample crosswalk. Treatment symbols apply to this focal set. Empty treatment fields on wider references do not establish unmanipulated sampling. The reference catalogue supplies descriptions at varying resolution. Labels reflect source material and sampling context, rather than a standardized biome ontology. The description for HZ254 was supplemented from [the original isolate paper](https://doi.org/10.1371/journal.pone.0035279). The Kap København label indicates ancient sediment. No modern habitat is assigned to it.

To rebuild the included habitat table from the source records, run the following and compare the files. Both source tables are checksum-locked in habitats.py.

```bash
python3 habitats.py "$STAGE/run92/panel.tsv" "$FOCAL_METADATA/MAG-origins.tsv" "$ARCHIVED_RUN/methanoflorens_metadata.txt" "$STAGE/labels.tsv"
cmp biomes.tsv "$STAGE/labels.tsv"
```
