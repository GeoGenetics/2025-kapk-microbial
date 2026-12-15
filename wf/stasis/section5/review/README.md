# Figure 7 | Local sequence diversity in Arctic wetland methanogens

**Internal candidate for author review.** The current order follows the local DNA observation, its evolutionary context and the search for comparable signatures in environmental reads. The ten supplementary sheets retain the broader tests. No submission file has been replaced.

## Where each claim belongs

1. **Recovering local diversity.** Start with the methane-producing group and the two sediment reconstructions. The 119_50 assembly contains pattern A within bin_32 and B outside the bin. At this locus a single consensus loses information. The two assemblies share 293,676 callable positions and differ at 318. None of those 318 differences lies in the highlighted segment. See Fig. 7a and S1, S2, S7 and S10.
2. **Testing the evolutionary interpretation.** Introduce the time tree as a conditional analysis. The longer terminal branch in substitutions and the recurrence of B in 13 exact modern matches are distinct observations. Neither gives the age of B. Give the rate and prior sensitivity in the text, with the chronograms and continuous contrasts in S2–S6.
3. **Checking within-sample support.** In each dataset, both A and B have at least five distinct footprints spanning each adjacent marker pair. Both counts exceed the sum of mixed links at each of the 47 comparisons within each dataset. These are overlapping observations. They neither phase several hundred bases continuously nor estimate relative abundance. See Fig. 7c and S7 and S10.
4. **Looking beyond assembled genomes.** Chersky soil DNA contains both A-like and B-like partial matches in one library. Alaskan wet-sedge RNA contains B-like matches in all six libraries and A-like matches in two. The mesocosm comparison describes RNA recovery and cannot establish strain-specific expression, ancient activity or a community methane flux. See Fig. 7d–e and S8 and S9.

## Panel guide

**a, Two patterns at the tyrS–aIF1A locus.** The columns are 48 distinguishing sites in genomic order, spaced by rank. Sequence A spans 337 bases on k141_72789 and B spans 332 bases on k141_1411. A and B have 335 and 330 callable bases respectively. The pooled long-unmerged contig k119_180625 matches B at the 46 callable markers. It lies outside bin_93. Two records of the S13 fragment share the same endpoints and sequence, yielding one footprint. Only the two 101 bp ends were sequenced. The internal 215 bp remain unknown. Terminal damage in S1 is library-level evidence. A separate age or damage estimate for each local pattern is unavailable.

**b, Conditional time tree.** BEAST 2 maximum clade credibility summary at median node heights on the fixed 20-tip topology. GCA963719035 is omitted from the drawing only. The square marks the imposed 1.92 Ma date for bin_32. The circle and bar give the bin_93 median and 95% highest posterior density interval under model OL, with separate terminal rates. The paired age difference is 0.26 Myr (95% HPD −0.78 to 1.49). Support for younger bin_93 is 67.4% versus 77.7% in prior-only runs. The rate ratios to background are 0.41 (0.10–2.35) and 0.72 (0.21–3.93). The models cannot independently date the sediment or demonstrate evolutionary stasis.

The symbols show observed tract matches, separate from clock inference. Among 17 modern tips, 13 match B across all 330 callable bases without gaps, one alignment has three gap columns and another has two substitutions. All 15 have the 48 B markers. Two lack an interpretable alignment. The dashes do not establish sequence absence. The unbinned B sequence has no tip age. See tree-locus.tsv for accessions and sampling locations. The wider assembly search in S8 counts 35 exact records including 16 distinct identified BioSamples, a different denominator from the chronogram.

**c, Local linkage.** Dots show medians and lines show the full range over the 47 pairs of adjacent markers, on a log10(n + 1) scale labelled in the original counts. Mixed links join an A marker to a B marker or the reverse. Footprints collapse identical offsets and orientation. S17 and 119_50 share material. S13, S16 and S17 aggregate preparation types within specimen. Long unmerged reads alone do not support all links.

**d, Siberian soil DNA.** The exact-context screen identifies 84 A-like and 36 B-like pairs in SRR10489834. Median marker counts per qualifying pair are 6 and 14.5, respectively. Neither represents a complete tract. In the wider assembly search, the closest ungapped A sequence differs at four of 335 callable bases.

**e, Alaskan RNA.** Symbols show positive matches per 10 million sequenced pairs. The right column retains raw counts, including every zero. Each row represents one library. The labels 0, 4 and 24 hours refer to the mesocosm sampling schedule. Read counts by library, depth, marker coverage and the stricter non-overlapping window check are in RNA-depth.tsv. The tests use candidate reads already retained from the archive and do not test for missed candidates. The community expression measurements and broader mapped-read analysis in S9 use different criteria.

## Reproduction

Run in this directory with base R, ape, Cairo, sha256sum and pdfunite. The candidate ZIP and numerical inputs are for internal review. The case-sensitive files below reproduce this revision of the main figure. The companion clock package supplies the original ten supplementary sheets.

    Rscript breadth.R candidates.zip
    Rscript review.R
    pdfunite Figure-7-review.pdf Supplement.pdf Complete.pdf

The marker screen intersects fully callable centred 21-base windows of the two polished sediment sequences. Thirty-five markers remain, including 14 transversions. Each pair is counted once, requires two distinct markers with Q30 centres and at least one transversion, and is excluded if conflicting templates match. The stricter check requires non-overlapping windows on one read end. The breadth script checks the earlier counts before reporting the additional summaries. The plotting script checks clock hashes, tree structure, the per-tip marker comparisons and the sample denominators. No new BEAST chains were run.
