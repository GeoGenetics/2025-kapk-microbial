# Figure 7 | Methanoflorentales in the Kap København sediments and modern samples

Internal review version. Start with Section-map.md and Complete.pdf. This version places the conditional chronogram in the main figure. The original paper, earlier figure and public website are unchanged.

## Panel guide

**a, Conditional chronogram and independent comparison of a translation locus.** The BEAST 2 maximum clade credibility summary uses median heights, the fixed 20-tip topology and separate rates for 119_50, bin_93 and the background (OL). The square marks the imposed 119_50 age. The circle and bar show the median and 95% highest posterior density interval of the bin_93 age. A vertical dashed line marks 1.92 Ma. All 17 modern tips are shown. Outgroup GCA963719035 is included in inference and omitted from view. Source labels reflect reported metadata. See tree-locus.tsv for full identifiers, locations and alignment results. The B columns are observed matches to the separate unbinned sequence in panel b. They are not dates, branch support or ancestral reconstructions. The two missing alignments have no result, not evidence of locus absence. One alignment has three gap columns and one has two substitutions. The B tract comparison uses its 330 callable bases.

**b, Local DNA patterns.** Columns index the 48 markers in sequence order across k141_72789 positions 19,117–19,453. The A and B tracks come from k141_72789 and k141_1411, respectively. Markers are equally spaced by rank. The third track is k119_180625 from the pooled long-unmerged assembly. This 880 bp sequence lies outside bin_93. The S13 footprint covers 17 B markers across two 101 bp ends. The 215 bp gap has no sequence observation. Two read names share endpoints and sequences and count together.

**c, Support for both patterns within the sediment.** Horizontal lines show minima to maxima across the 47 successive marker pairs. Dots show medians. Counts are distinct read offsets and orientations on a log10(n + 1) scale labelled in original units. Grey includes A–B and B–A links. These observations overlap. They cannot establish two fully phased genomes or strain proportions. S13, S16 and S17 aggregate available fractions. S17 shares material with 119_50.

**d–e, Modern DNA and RNA.** The exact-context screen uses 35 markers with unmasked 21-base windows in both polished tracts. Paired templates must match at least two distinct markers, including a transversion, with Q30 at the centre and no conflicting template support. RNA libraries come from PRJNA666429. Each pair of cells represents separate libraries at that sampling time. Counts use archived candidate reads. Modern soil collection does not date the underlying DNA. A-like and B-like assignments describe local sequence matches. The 35 exact B records in the larger assembly screen and the 35 eligible read markers refer to different measurements.

## Reproduction

Run in this directory with R, ape, Cairo, sha256sum and pdfunite available. The first R script checks the BEAST tree digest, topology, node heights, alignment identity across the focal tips, and supplied marker summaries. It sources chronogram.R to build the main PDF and SVG. S1 through S9 are included from the validated biological package. S10 retains the genome-wide recurrence screen and detailed link profiles.

    Rscript supplement-time.R
    pdfunite supplement/*.pdf Supplement.pdf
    pdfunite Figure-7-chronogram.pdf Supplement.pdf Complete.pdf

To regenerate the read screen, run the following before the figure step.

    Rscript screen.R candidates.zip
    cmp counts.tsv inputs/counts.tsv

The dating tables come from the original 64 BEAST runs. No new MCMC was performed. See clock-tables for scalar diagnostics, priors and age summaries and supporting-tables for the panel data. Model-dependent conclusions and the full supplementary figure key are in Section-map.md.
