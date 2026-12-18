# Single-residue controls for the Section 5 ESM-C comparisons

The matched comparisons isolate one amino acid change while holding the rest of each sequence fixed. Neither state is assumed ancestral. Each effect is alternative minus bin_32 state. The reference letters are observed in bin_32, even when the sequence background is modern. A reverse swap constructs the bin_32 residue in a protein carrying the alternative. The two directions need not represent independent contexts.

## Results

A100 job 25223952 processed 390 unique protein sequences for 64 observed comparisons at 62 positions in nine protein families. The 383 directional tests comprise 246 matched modern tests, 73 tests with other modern predictions and 64 sensitivity tests using bin_32 sequences with unresolved residues retained as X. They reduce to 370 distinct sequence pairs, including 233 matched modern pairs. All 316 previously encoded modern residue positions passed the hidden-state and activation checks. Raw, unweighted top-64 activations were used throughout.

Both states occurred naturally in the length- and offset-matched modern proteins for 25 comparisons. Of these, three gave only one unique sequence pair. In 21 of the remaining 22 comparisons the leading feature and its sign agreed across all backgrounds and with the natural comparison. MtrE 161 was the exception. These 21 comparisons involve 11 distinct feature IDs. Only TyrRS 112 had at least two distinct natural protein sequences carrying each state. A reproducible swap response in several sequences does not imply independent substitutions in nature.

Across all 50 previous whole-protein comparisons, 44 retained their leading feature and sign in every matched swap. Six did not, including MtrH 241 and 244. The latter two switches yield features associated with tyrosine and threonine respectively. Both Tibetan MtrH predictions differ in length from the matched template and carry other differences. An isolated swap cannot identify which of those differences caused the earlier signal.

For all 21 consistent comparisons, the residue with higher activation also showed higher mean activation at unrelated positions in the other eight protein families. Seventeen comparisons have composition labels. The remaining four involve detectors for leucine or valine. For TyrRS 112, five distinct matching and two alternative modern proteins give six unique backgrounds after collapsing an identical pair. The median change in raw feature 13480 for alanine to serine was −2.80. Across 23 unmodified, length-matched proteins from the eight other families, this feature fired at 798 of 815 alanines and 0 of 471 serines. These are descriptive residue counts with shared ancestry.

Twenty of the 21 consistent comparisons had the same leading feature and sign on the X-containing bin_32 prediction. None of the nine bin_32 proteins is fully called. Twenty-three of the 64 contrasts have an unresolved residue within five positions. These X-containing predictions cannot validate biochemical activity in ancient organisms.

## Structural control

In 24 of 35 evaluable positions the median model response was greater at spatial neighbours than at equally sequence-distant controls. For the 21 consistent comparisons above, the corresponding figure was 9 of 15. The structure filter, thresholds and aggregation are in DESIGN.md. The A01 Mtr complex and TyrRS models and the TP1 MCM model were checked against their template sequences and site coordinates. The TyrRS 112 site is in a predicted helix with pLDDT 98.0. Only one neighbour-control pair qualified there. No mutant structures were fitted. These comparisons concern how sequence representations change, and do not measure changes in protein conformation, catalysis or methane production.

## Reproduction

The original figure layout is required for generating inputs. GRAPH21 points to graph21 under section5-figure. ECO points to the audited FP32 eco directory. The extraction uses the same ESM-C 6B backbone, pinned Atlas checkpoint and pinned Biohub sae.py as the parent workflow. Use the existing offline kapk_loader on PYTHONPATH. The extraction verifies float32 at the input to block 60. The archive includes the generated inputs and states.npz for CPU-only replay. Set WT_HIDDEN to the **full precision** hidden.npz beside the FP32 eco folder. Biohub metadata is cached by public numeric index.

```bash
python3 prepare.py "$ECO" "$GRAPH21"
python3 models.py "$GRAPH21" "$ECO"
python3 infer.py "$BIOHUB_SAE_PY" "$ATLAS_WEIGHTS"
python3 paired.py "$ECO"
python3 composition.py
python3 specificity.py "$LABEL_CACHE"
python3 validate.py "$ECO" "$WT_HIDDEN"
```

The main result table is specificity.tsv. In per-background.tsv, the subset column separates the primary matched, other_prediction and KapK_X tests. The two_contexts_both field in specificity.tsv requires both native states, at least two sequence pairs and consistent feature identity and direction. The two_per_state field requires at least two distinct native sequences on each side. Missing fields mean a comparison was unavailable or a common feature could not be assigned.
