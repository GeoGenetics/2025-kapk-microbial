# Kap København microbial communities: analysis files

These files go with the paper on the 2-million-year-old microbial communities of the Kap København Formation, North Greenland, and with the analysis code at <https://github.com/GeoGenetics/2025-kapk-microbial>. They hold everything needed to rebuild the community analyses, Fig. 7 and the supplementary tables from stored inputs. Raw sequencing reads are not here. The [re-extraction reads](https://doi.org/n59w) and the [taxonomic database](https://doi.org/n6ks) are archived separately on ERDA.

## What to download

If you only want to look at the *Methanoflorens* dating results, open [clock-viewer.html](clock-viewer.html) in a browser. It shows the chronograms, age estimates and chain diagnostics for the four clock models. You don't need to download anything else.

| File | What it contains | Size |
|------|------------------|------|
| community-data.tar.gz | Input tables for the community analyses and the eight source tables in manuscript/tables | 1.0 GB |
| community-results.tar.gz | Intermediate community results, including the 22 sets of KEGG hits | 0.5 GB |
| methanoflorens-analyses.tar.gz | The BEAST2 clock runs (`analyses/beast2-runs.zip`, 64 chains), the dating alignment and tree, HyPhy and ESM-C inputs and outputs, MAG quality reports (`mag-quality/`) and the reference results the scripts check against (`expected/`) | 0.4 GB |
| figure7.tar.gz | Data, protein models and mapping tables behind Fig. 7 | 76 MB |
| pangenome.tar.gz | The 21 genomes in the *Methanoflorens* pangenome and the anvi’o graph engine used to build it | 9 MB |
| marker-phylogeny.tar.gz | Genomes, marker HMMs and metadata for the broad archaeal marker phylogeny | 51 MB |
| supplement-inputs.tar.gz | Source workbooks, table cells, Extended Data and contig damage used to build the supplementary material | 71 MB |
| table-revisions.tar.gz | Inputs for the revised Supplementary Tables 1, 2, 6, 26–30 and 32, the match-length results behind Table 33, and Tables 25 and 31 as submitted | 0.9 MB |
| community.sha256 | Checksums of every file inside the two community archives | |
| SHA256SUMS | Checksums of all files in this folder | |

Each archive unpacks into a folder with the same name (for example `figure7/`). `methanoflorens-analyses.tar.gz` unpacks into `analyses/`, `expected/` and `mag-quality/`.

## Rebuilding the results

Clone the analysis repository and download this folder. Then, from the repository's `analysis/` directory, with `DATA` set to the absolute path of the download:

```bash
(cd "$DATA" && sha256sum -c - && sha256sum -c SHA256SUMS) < .scripts/v4.sha256
tar -xzf "$DATA/community-data.tar.gz"
tar -xzf "$DATA/community-results.tar.gz"
sha256sum --quiet -c "$DATA/community.sha256"
bash scripts/13--methanoflorens.sh unpack "$DATA" revision
bash scripts/13--methanoflorens.sh all revision paper
```

The first line checks that your download matches the version the repository expects. The `unpack` step checks every file against checksums kept in the repository. The last step recomputes the clock estimates from the stored BEAST2 chains, rebuilds Fig. 7 and the supplementary material, and compares them with the reference results. It does not rerun BEAST2, HyPhy or ESM-C. Those steps need raw inputs, databases or GPU model weights that are not included here. The analysis repository lists the software and versions.

## Licence

`pangenome.tar.gz` includes the unmodified [anvi’o pangenome graph engine](https://github.com/merenlab/anvio/blob/master/anvio/pangenomegraphengine.py) (SHA-256 d57423cf3c0a02af23e57d25a4bb58d8e95017790157e03784d730b29f9155ad), distributed under the [GNU GPL v3](anvio-GPL-3.0.txt). Third-party datasets keep their own terms.
