# Exploratory ESM-C residue comparisons

This analysis compares naturally occurring complete modern protein sequences. The bin_32 residue defines the comparison state. No ancestral sequence or bin_93 sequence is encoded. The alignment-derived calls come from the same 19 modern ingroup genomes as Fig. 7. Tree topology is not an input.

Use Python 3.12 with pandas and NumPy. The archived eco directory contains inputs.json, encoded.tsv, calls.tsv, sae.npz and contrasts.tsv, with digests recorded in inputs.sha256.

```bash
python3 esmc/replay.py "$INPUTS/eco" contrasts.tsv
```

The script verifies the 36 distinct sequence digests and 316 encoded residue offsets, recomputes contrasts from the saved ESM-C 6B block 60 k64 sparse autoencoder activations, and compares feature IDs, effect sizes and counts to the archived results. It does not rerun inference or use the catalogue labels to select features.

For each alternative observed in a complete modern protein, compare its mean activation with the mean across modern proteins carrying the bin_32 state. Count a protein sequence once per state irrespective of how many genomes carry it. Stable means that every cross-state pair has the same largest absolute feature difference and sign. Multiple backgrounds require at least two distinct protein sequences carrying each state. Fifty contrasts at 49 of 62 variable sites were evaluable. Eight passed both criteria, six in MtrH and two in TyrRS. These are exploratory consistency criteria. Linked substitutions and shared ancestry preclude inferring a causal effect on protein function or methane production.
