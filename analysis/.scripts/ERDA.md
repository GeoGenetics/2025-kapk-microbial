# Kap København microbial communities

Use the matching revision of GeoGenetics/2025-kapk-microbial. Verify the download with `sha256sum -c SHA256SUMS`. Extract into a clean directory to avoid mixing revisions.

| Archive | Contents |
|---------|----------|
| data.tar.gz | Community input tables and the eight source tables in manuscript/tables |
| results.tar.gz | Intermediate community profiles, including the 22 sets of KEGG hits |
| Fig7-inputs.tar.gz | Figure data, selected protein predictions, controls and mapping tables |
| Supplement-inputs.tar.gz | Source workbooks, table cells, Extended Data, protein atlas and contig damage |
| Replay-inputs.tar.gz | Clock alignment, topology, XMLs and traces, ESM-C and HyPhy inputs, community MAG reports and reference results |
| Section5-graph-inputs.tar.gz | Polished MAG panel and the pinned anvi’o graph engine |
| Context-inputs.tar.gz | Broad marker phylogeny inputs, including HMMs and habitat metadata where available |

From the repository's `analysis/` directory, set `ERDA` to the absolute path to this download.

```bash
tar -xzf "$ERDA/data.tar.gz"
tar -xzf "$ERDA/results.tar.gz"
sha256sum --quiet -c "$ERDA/community.sha256"
bash scripts/13--methanoflorens.sh unpack "$ERDA" revision
bash scripts/13--methanoflorens.sh all revision paper
```

See the repository for the R scripts, software requirements, optional phylogenies and pangenome inference. The replay uses stored model outputs. Raw sequencing reads, large external databases, proprietary fonts and pretrained model weights are separate. The age of bin_32 is a calibration in the constrained models.
