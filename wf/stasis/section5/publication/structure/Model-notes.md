# Figure 7 structure proof

The highlighted residues mark positions with an amino acid difference between bin_32 and at least one modern genome. None of the highlighted sites required filling an unknown amino acid. The models use the unmasked AMBER consensus for 119_50, with the original assembly as a sensitivity analysis. This is a modelling choice for mixed positions. It does not resolve a single ancient haplotype. The masked genome, clock, and comparative site counts remain unchanged.

ColabFold 1.6.1 predicted the eight-chain Mtr complex (chains A–H correspond to E, D, C, B, A, F, G, H) using AlphaFold2 Multimer v3. TyrRS and MCM used AlphaFold2 pTM. Five models per query, three recycles, seed 0. For the ancient queries, homologues came from the control alignments with every query copy replaced. No control structure was supplied as a template. These matched alignments do not constitute independent sequence searches. Camera orientation uses the modern controls.

The top consensus models gave mean pLDDT 89.69 for Mtr, 90.74 for TyrRS and 82.11 for MCM. Mtr ipTM was 0.83. One of the 62 highlighted sites had pLDDT below 70, MCM Asp141 (67.56). Avoid inferring precise local geometry there. The models provide structural context. Sequence conservation and predicted geometry alone cannot establish function, fitness, methane production or persistence through thaw.

## Verification

We matched the PDB sequences, the coding triplets, the chain identifiers, positions and coordinates for all 62 highlighted residues to the comparison table. The other 12 variable sites in panel E belong to aIF1A and Mch, which are not displayed as structures. No comparison calls, models or site counts changed during the colour revision.

Comparison of the top-ranked consensus and assembly predictions after rigid superposition gave Cα RMSDs of 0.486 Å for Mtr (1,318 sites), 0.054 Å for TyrRS (305 sites) and 0.102 Å for MCM (583 sites). The comparison included sites eligible for the sequence analysis with pLDDT of at least 70 in both predictions. These values measure sensitivity to the sequence choice under the same modelling setup. They do not measure error relative to an experimental structure.

The exposed line in the earlier rendering belongs to MtrF. The first 24 residues have pLDDT between 15.23 and 47.53. No highlighted site lies in this stretch. It remains in the PDB. The drawing omits this N-terminal segment to avoid implying a resolved physical connection to MtrH.

TyrRS positions 298, 309, 331, 339, 341 and 342 are variable relative to bin_32. At each position, the alternative residue occurs on k141_1411 in the same 119_50 assembly. The 517-bp contig lies outside bin_32. The pattern cannot distinguish separate populations, gene copies or assembly effects. The six sites should not be described as substitutions acquired since deposition.
