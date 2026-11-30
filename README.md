# quetzal_code

Everything needed to regenerate the analyses and figures of the Quetzal manuscript.
Each folder holds its code and writes its outputs inside itself, so the folder
layout is the map of every file the figures read.

| Folder | What | Run order |
|---|---|---|
| `inputs/` | public inputs: `fetch_inputs.sh` (single files), `fetch_snaptron.sh`, `fetch_bigwigs.sh` | 1 |
| `quetzal_runs/` | Quetzal v0.1.1 gene-level and genome-wide outputs (run Quetzal, drop `output/` here) | 2 |
| `expression/` | recount3 TCGA gene expression | 2 |
| `mutation_processing/` | cBioPortal mutations, GRCh38 merge, AlphaMissense | 2 |
| `leafcutter_analyses/` | junction tables, PSI, LeafCutter2 classes, differential splicing | 3 |
| `support_tables/` | covariates, aggregated PSI / RPM | 3 (after leafcutter steps 1-3) |
| `gene_level_analysis/` | per-cohort tests on gene-level fits; Supp. Fig. 1 panels | 4 |
| `gsp_analysis/` | GSP characterisation (top junctions, CMH enrichment) | 4 |
| `mutation_recalling/` | WXS / RNA-seq re-calling, YLPM1 biallelic analysis | 4 |
| `coverage_tracks/` | genome-browser track inputs | 4 |
| `benchmarking/` | Quetzal vs LeafCutter (Fig. 1b) | 4 |
| `gist/` | GIST cohort (HRA005970), Fig. 4f | 4 |
| `figures/` | figure code; each `figure<N>/compose.R`, `supplementary/build_all.sh` | 5 |
| `zenodo/` | builds the Zenodo data deposit (flashier fit, GSP score/loading tables, all `leafcutter_ds` output) | 6 |

Figure scripts locate this directory by walking up to the marker file
`.quetzal_root` and build paths as `file.path(QROOT, "<folder>/<file>")`, so run
them from inside it. The analysis pipelines use paths relative to their own folder.

This repository holds code only; no data or outputs are included. Two steps need
controlled-access TCGA data (GDC/dbGaP): the GSP differential-splicing runs
(`leafcutter_analyses/diff_splicing/`, from RNA-seq BAMs) and the mutation
re-calling (`mutation_recalling/`, from WXS and RNA-seq BAMs). Without that access,
use their published results instead: the `leafcutter_ds` output of every
differential-splicing run is in the Zenodo record
(https://doi.org/10.5281/zenodo.XXXXXXX, built by `zenodo/build_deposit.R`), which also
holds the genome-wide flashier fit; the samples in each run are Supplementary
Table 4 and the re-called mutations Supplementary Table 2.
