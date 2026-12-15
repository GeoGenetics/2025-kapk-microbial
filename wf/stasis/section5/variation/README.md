# Figure 7 | Sequence variation in Kap København methanogens

Local figure candidate. The assembled genomes, clock and modern genomes are the frozen Section 5 inputs. Recruitment is reported at the assembly level in the source locus column. The dated alignment is unchanged. The output is 183 mm wide. The PDF and SVG are vector files.

## Reading the figure

**A** The 119_50 extraction yielded KapK 119_50 (bin_32). KapK Long pool (bin_93) came from unmerged Illumina pairs in the long-DNA fractions of S13, S16 and S17. S17 and 119_50 share sediment material. The names describe the sources. The BEAST 2 chronogram uses median heights on the fixed 20-tip topology with separate sediment rates (OL). The outgroup GCA963719035 is included in inference and omitted from view. The 1.92 Ma date is imposed. The median for KapK Long pool is 1.66 Ma with a 95% HPD of 0.43–2.70 Ma. The interval includes the calibration. The age ordering and evolutionary slowdown remain unresolved.

**B** Each column is one of 318 differences in 293,676 jointly callable aligned bases. Each modern row uses the same columns. Colour shows equality to either sediment call, a third base or an uncalled site. The three groups describe which **sediment bases** are observed in the 17 modern genomes. A third allele can also occur. Columns are ordered by sharing and call pattern, so neighbouring columns need not be physically linked. All sites have 14–17 modern calls. Both sediment bases occur at 63 sites, including 23 of 119 transversions. Restricting to complete modern calls leaves two such sites among 73. These summaries condition on variable sites and coverage. They do not measure genome-wide ANI, assign changes to branches or date the variants.

The rightmost column is a source-level observation at the tyrS–aIF1A locus. A occurs in bin_32. The dagger shows B at assembly level on a separate 119_50 contig and on the recruited 880-base pooled contig k119_180625. The latter agrees at 46 callable markers with two masked, so B† is a partial pattern. Neither observation establishes physical linkage to the adjacent tree tip. No added contig was used for dating. Of 17 modern genomes, 13 match B across all 330 callable bases without gaps, two retain all 48 markers but have three gap columns or two substitutions (B*), and two lack a qualifying alignment. A dash indicates missing evidence. The 337-base interval supplies none of the 318 columns.

**C** Marker coordinates and gene limits refer to k141_72789. The two 101-base ends of one distinct S13 insert support 5 and 12 B markers. The dashed gap annotates 215 unread bases on the insert, with end markers projected onto the 119_50 coordinate system. Profiles count distinct footprints spanning adjacent marker pairs, including mixed links, across 47 intervals per dataset. Footprints can span several intervals. The plots support two local sequence patterns. They cannot phase whole genomes or estimate population abundance.

**D–E** A-like and B-like pairs match at least two of 35 shared markers using exact 21-base contexts and Q30 centres, with at least one transversion. Chersky soil DNA (SRR10489834) yielded 84 and 36 such pairs. The Alaskan mesocosm RNA panel shows each library per 10 million sequenced pairs. Open symbols indicate zero. The B-like signal occurred in six wet-sedge libraries and one tussock library. This screen does not identify a transcribing strain, a selective advantage, or methane flux.

## Companion controls

The matrix shows differences per kb over shared callable sites for each pair. The diagonal is omitted and the sediment comparison outlined. All 17 matched comparisons place KapK 119_50 closer to each modern genome by raw mismatches than KapK Long pool. The contrast is sensitive to evidence filters, particularly the multi-library subset in modern.tsv. The modern references share ancestry. Do not treat them as independent trials. The 63 sites fall to 47–63 in leave-one-reference-out checks. The four clock scenarios show the prior and posterior for the paired age difference. Shared and separate refer to whether 119_50 shares the background rate at a fixed age. The two free analyses bound both tip ages at 2.7 and 5.4 Ma. All four posterior intervals include zero. The recruitment sheet shows the combined exploratory sequence set. The remaining ten sheets are retained as supporting analyses with their original technical identifiers.

## Reproduction

Run in the local package directory with R, ape, Cairo, sha256sum and pdfunite. The script checks tree identity and topology, tip dates, marker calls, and all 318 variant columns. The tabular inputs, site order, reference jackknifes and figure data are included. The ten-page Supplement.pdf is a frozen input from the preceding internal package.

    Rscript breadth.R candidates.zip
    Rscript sensitivity.R
    Rscript variation.R
    pdfunite Figure-7.pdf Figure-7-controls.pdf recruitment/Recruitment.pdf Supplement.pdf Complete.pdf

The two files named differences.tsv are distinct. The file inside inputs records the 318 sediment differences. The generated top-level table contains all 171 pairs of displayed genomes.
