# Figure 7 | Local genetic diversity in Arctic wetland methanogens

**Internal alternative for Section 5**
Read Section-map.md first. It assigns one inference to each paragraph and identifies the figure evidence. Complete.pdf contains the proposed main figure followed by nine supplementary sheets. The numbering is provisional within this section. The earlier figure and submitted manuscript are unchanged.

## Panel key

**a, Recurrence of sequence differences.** Each column represents one of 318 differences between the two sediment reconstructions over 293,676 jointly callable sites, in alignment order. All 318 columns are retained. The second row marks the 119 transversions. The 53-genome ingroup screen records both sediment bases at 130 sites, including 81 with support in distinct samples. The other 49 lack confirmation across distinct sample identifiers. Grey includes sites where one or neither state was observed. Reference coverage and sample representation vary. This is a separate analysis from the 17 modern genomes plus outgroup in BEAST.

**b, Local sequences spanning the tyrS–aIF1A junction.** Markers are equally spaced by rank from 19,117 to 19,453 on k141_72789. A and B are two local 119_50 sequences on k141_72789 and k141_1411, respectively. Their lengths differ by five bases. The gene assignments come from the A coordinate system. The independently assembled pooled long-extraction contig k119_180625 is unbinned and matches B at 46 callable markers. Dashes mark two masked positions. The 417 bp S13 footprint covers five and twelve markers on opposite ends. The unobserved bases must remain unphased. This region is examined independently of the clock differences.

**c, Support in sediment DNA.** Each trace counts distinct read offsets and orientations for a pair of neighbouring markers in exact local sequence contexts. Both calls require Q30 and a distance of at least five bases from read ends. A and B identify links consistent with the two sequences. Grey sums the two mixed orientations of the alleles. Counts use log10(n + 1) coordinates, labelled with original values. Positions and read footprints overlap. They cannot be treated as independent molecule counts or used as strain proportions. S13, S16 and S17 aggregate available fractions within specimen. 119_50 and S17 use the same material. Long paired reads alone do not support all 47 links.

**d, Modern soil DNA.** In Chersky run SRR10489834, the shared-window screen yields 84 A-like and 36 B-like paired templates. The stricter, same-end non-overlap test yields 73 and 35. The lower table compares ungapped matches across each polished tract's own callable positions. B has 35 exact records from 16 identified BioSamples and 13 unresolved records. The A match is near-exact. Collection in a modern study does not date soil molecules.

**e, Alaskan RNA.** The same marker screen was applied to the archived candidate FASTQs from 12 libraries in PRJNA666429. Each group has two libraries at baseline, 4 h and 24 h. Rows are ordered by run within habitat and time and do not imply paired individuals across habitats. A-like pairs occur in two wet-sedge libraries, both with B-like pairs. B-like pairs occur in all six wet-sedge libraries and one tussock library. Values are counts, with per-library sequencing totals in RNA-counts.tsv. The tests do not establish strain-specific activity. Potential contributions from shared sequence, residual DNA and variation in organism abundance remain.

## Supplementary figure and table map

| Sheet | Question | Numerical source |
|---|---|---|
| S1 | Do the four assigned libraries show end-specific damage? | inputs/position-summary.tsv and supporting tables |
| S2 | Which genomes, branch comparisons, extraction fractions and sensitivity tests were used? | inputs/genomes.tsv, Branches.tsv, dating.tsv and supporting tables |
| S3 | How do data-conditioned ages and rates compare with effective priors? | inputs/dating.tsv, rates.tsv and chains.tsv |
| S4 | Which model fixes 119_50 to 1.92 Ma? | Both L and OL. The figure contains both chronograms. |
| S5 | How sensitive are free tip ages to bounds? | Neither tip fixed. F27 allows 0–2.7 Ma and F54 allows 0–5.4 Ma. |
| S6 | Are coding differences unusually low, and is the pathway sufficiently represented? | inputs/callable.tsv, matched-robustness.tsv, ancestral-calls.tsv and supporting tables |
| S7 | Which preparations and physical fragments support the two local sequences? | inputs/edges.tsv, bam-check.tsv and checkpair.tsv |
| S8 | Do more restrictive modern marker criteria change the observation? | counts.tsv, dictionary.tsv, inputs/tract.tsv and exact.tsv |
| S9 | How does the broader regional RNA signal relate to community transcripts and time? | inputs/ecology.tsv, by-pattern.tsv and supporting tables |

S1–S6 and S9 retain the earlier validated supplementary sheets. S7 and S8 are new. In S9 the mapped regional screen and separate 43-marker proxy comparison use different definitions. Their counts cannot be combined with the 35-window test in Fig. 7d–e. The 75 versus 2 mapped regional RNA pairs and the new 61 versus 2 B-like pairs answer different questions. S4 and S5 omit the distant outgroup from display only. All calculations include it in the 20-tip analyses. Cite the continuous paired estimates with the constant-event caveat in inputs/event-caveats.tsv.

## Reproduction

The R scripts use base R with Cairo and SVG support. Execute from this directory.

    Rscript screen.R candidates.zip
    Rscript supplement.R
    cp S7-linkage.pdf S8-detection.pdf supplement/
    pdfunite supplement/*.pdf Supplement.pdf
    pdfunite Figure-7-biology.pdf Supplement.pdf Complete.pdf

The marker screen uses the intersection of 21-base windows fully inside the two polished 119_50 tract sequences, excluding masked windows in either template. Of 48 markers, 35 qualify, including 14 transversions. Each exact match is checked in both orientations with Q30 at the centre. Pairs are counted once by spot ID and excluded if both templates have any support. The main count requires two distinct markers with at least one transversion. The stricter check requires two such markers at least 21 bases apart on the same end. No genome-wide uniqueness criterion is imposed. These are exploratory remeasurements of archived candidate reads. Missing reads outside the original candidate screen cannot be evaluated.

The separate supporting tables and clock archive allow deeper inspection. The local companion is for internal review only. No raw-data publication or manuscript replacement has been made.
