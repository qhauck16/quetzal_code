# build_deposit.R

## Purpose & context
Stages the Zenodo record promised in the manuscript's Data availability: "Genome-wide splicing
programs (their gene-level junction group loadings and per-sample scores) and the differential
splicing results underlying Figs. 2–4". Requested 2026-11-30. Uploading to Zenodo is done by hand
(needs the account owner's login); this only builds the folder.

## Decision rationale
- **RDS plus plain tables.** The flashier fit is the exact object every figure reads, so it goes in
  as-is. L and F are also exported as gzipped TSVs so readers without R/flashier can use them.
- **Same normalisation as the figures.** `flashier::ldf(type = "i")`: each GSP's sample scores max
  at 1, scale D absorbed into F (as in figure2/scripts/build_cache_panel_b.R).
- **Only `leafcutter_ds` output** (cluster_significance + effect_sizes) per run, as requested; not
  the junction files or count tables (those contain controlled-access-derived per-sample counts).
- **Null runs are included**, folder suffix `_null` (they live in diff_splicing/control_results/).
- **Hard link, not copy,** for the 3.5 GB RDS (same /project2 filesystem); falls back to a copy.

## Gotchas & warnings
- Loading the RDS needs ~20 GB RAM: run via build_deposit.sbatch, not on a login node.
- Output is outside the git repo (`../zenodo_deposit/`, or `$ZENODO_OUT`).
- DEPOSIT_README.md is copied into the deposit as README.md; edit it there, then re-run.
- The sample lists for every run are Supplementary Table 4
  (figures/supplementary/tables/build_table_diff_splicing_samples.R), referenced from the README.

- **Per-gene fits** are added by a separate script, build_deposit_fits.R (+ .sbatch), so the
  flashier/LeafCutter part need not be rebuilt. It keeps the 6,895 genes that contribute a
  junction group to flashier, taken from the junction-group names (no fit has to be opened), fits
  only (no dat.tsv), one uncompressed tar per chromosome (RDS is already compressed; Zenodo handles
  few large files better than ~7,000 small ones). Quinn preferred these over all 8,209 genes that
  passed the coverage cut-off (the extra ~1,300 contribute nothing to the GSPs).

## User preferences
- Quinn chose: flashier object + all leafcutter_ds outputs including the control runs; then
  (2026-11-30) the genome-wide per-gene fits of the 6,895 flashier genes, fits only.

## Input/output
- In: `quetzal_runs/genome_wide/softimpute_flash_300_qc_filtered.RDS`,
  `leafcutter_analyses/diff_splicing/{results,control_results}/<run>/leafcutter_ds_*.txt`.
- Out: `zenodo_deposit/{flashier/, leafcutter_ds/<run>[_null]/, README.md}`.

## File flow schematic
```
softimpute_flash_300_qc_filtered.RDS ──► build_deposit.R ──► flashier/{RDS, gsp_sample_scores, gsp_junction_group_loadings}.tsv.gz
results/<run>/leafcutter_ds_*.txt ─────┤                └──► leafcutter_ds/<run>/*.txt.gz
control_results/<run>/leafcutter_ds_*.txt ┘             └──► leafcutter_ds/<run>_null/*.txt.gz
DEPOSIT_README.md ─────────────────────────────────────────► README.md
```

## Upload (upload_to_zenodo.sh)
- `ZENODO_TOKEN_FILE=~/zenodo_token.txt bash zenodo/upload_to_zenodo.sh [deposition_id]` on a LOGIN
  node. Creates (or resumes) a DRAFT and uploads every file via the bucket API, checking Zenodo's
  md5 against the local file. It never publishes: metadata + Publish are done by hand in the web UI.
- Zenodo files are flat, so names are flattened (`genome_wide_fits_chr<N>.tar`,
  `genome_wide_fits_genes.tsv`) and `leafcutter_ds/` is shipped as `leafcutter_ds.tar`
  (`tar -cf leafcutter_ds.tar leafcutter_ds` in the deposit folder; not yet done by build_deposit.R).
- Draft id + bucket are cached in `zenodo_deposit/.zenodo_state`; re-running skips files already
  uploaded with a matching md5. First draft: deposition 24697113 (2026-11-30).
- The token is only ever sent as an Authorization header; never print it.
