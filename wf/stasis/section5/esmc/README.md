# Exploratory ESM-C residue comparisons

Use the audited eco directory. The earlier features came from a different sparse autoencoder and a different transformer state. Their feature IDs cannot be interpreted with the Atlas catalogue. Both replay tools reject the old contrasts.

The comparison uses 36 distinct modern protein sequences from the 19-genome panel. The bin_32 residue defines one state. Neither Kap København MAG is encoded. The neural network takes a sequence as input and does not use a phylogeny. A complete gene prediction here means no contig-edge flag or nonstandard amino acid, which does not guarantee a correct translation start.

## Rebuild from stored outputs

Run from the Section 5 directory with Python 3.12, pandas and NumPy.

```bash
python3 esmc/replay.py "$INPUTS/eco" contrasts.tsv
python3 esmc/length.py "$INPUTS/eco" length-check.tsv
```

This checks the six file hashes, 316 offsets and residue identities, recalculates the leading raw activation differences and checks labels against a frozen public Atlas lookup. Labels are model annotations and are not used in feature selection.

## Projection

The A100 extraction used ESM-C 6B (biohub/esmc-6b-2024-12, revision ffd268e4c72c4c9757066cd74e9a793bf7b24771), single proteins, evaluation mode and float32. In esm 3.3.0 the output of zero-based block 59 supplies the input to block 60. Remove the two special tokens. The audit archive includes the extraction script. Cached representations are retained alongside it in the local precision directory. The script calls the model directly because esm 3.3.0 logits enables CUDA bfloat16 autocast. Both autocast state and the block output dtype are checked. The projection takes a NumPy archive with tags equal to sequence SHA-256 digests, lengths in that order and key 59 containing the concatenated representations.

Use [Biohub's Atlas checkpoint](https://huggingface.co/biohub/ESMC-6B-sae-layer60-k64-codebook16384/tree/8d1b04bd6278c40ed72767d7f5ea5b2e95315e2f) and the [pinned Biohub implementation](https://github.com/Biohub/esm/blob/0e49787c701f63416d39b0007a2ee4269e740620/esm/models/esmc/sae.py). The script checks both hashes before loading. Run with PyTorch 2.9.1 and safetensors. Retain all six CPU threads for exact floating-point reproduction on the audit host.

```bash
python3 esmc/project.py "$INPUTS/eco" hidden.npz atlas.safetensors sae.py "$INPUTS/eco/atlas-labels.tsv" projected
python3 esmc/replay.py projected replayed.tsv
```

## Interpretation

For each alternative observed in modern sequences, compare mean raw top-64 activations with those for modern proteins carrying the bin_32 state. Count each distinct protein sequence once per state. Consistency requires the same leading feature and direction in every cross-state pair. Require two or more distinct sequences per state. These are descriptive criteria.

Of 50 comparisons at 49 of 62 positions, eight have multiple sequences per state. All eight are consistent at full precision. Six MtrH sites and TyrRS 210 share the two Tibetan alternative carriers. Their MtrH sequences are six residues shorter and one TyrRS prediction starts 26 residues later. TyrRS 112 is the only consistent comparison retained after removing both Tibetan genomes. Its leading feature describes amino acid composition. Neither a single-residue effect nor an ecological association follows from these comparisons.

The matched comparison restricts modern predictions to the length of the corresponding A01 protein and matching offsets. This is a conservative sensitivity analysis. It excludes genuine length variation as well as possible prediction errors. Of 25 contrasts still observable, only TyrRS 112 retains at least two sequences per state. It also meets this criterion without TP1, TP2, CH1 and A08. Sequence counts do not measure independent evolutionary transitions. The MtrH 127 consistency flag differs under mixed precision.

We use raw top-64 activations. Biohub's optional TF-IDF ranking of features across proteins addresses a different question. The released checkpoint includes unit scaling factors. We did not rank features using external UniRef90 weights or infer mechanistic effects.

[Single-residue controls](swaps/README.md) test both directions on fixed backgrounds and compare the results with non-focal protein families and structural contacts.
