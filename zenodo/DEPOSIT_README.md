# Quetzal manuscript data deposit

Data for "C* spliceosome interface mutations and YLPM1 loss drive aberrant splicing in cancer".
Code: https://github.com/qhauck16/Quetzal (v0.1.1) and the analysis repository archived with this record.

Files in this record (Zenodo stores files flat; the sections below describe each group):

| File | Section |
|---|---|
| `softimpute_flash_300_qc_filtered.RDS`, `gsp_sample_scores.tsv.gz`, `gsp_junction_group_loadings.tsv.gz` | flashier |
| `genome_wide_fits_genes.tsv`, `genome_wide_fits_chr<N>.tar` | genome_wide_fits |
| `leafcutter_ds.tar` (unpacks to `leafcutter_ds/<run>/...`) | leafcutter_ds |

## flashier/ — genome-wide splicing programs (GSPs)

| File | Contents |
|---|---|
| `softimpute_flash_300_qc_filtered.RDS` | The flashier fit (R, `flashier` 1.0.58) on 9,800 QC-passing TCGA tumor samples x gene-level junction groups. 300 factors were fitted (GSP #k is factor k); the manuscript analyses GSPs 1-50. |
| `gsp_sample_scores.tsv.gz` | Per-sample GSP scores (L). Rows: `rail_id` (Snaptron/recount3 sample ID); columns `GSP_1` ... Each GSP is scaled so its highest-scoring sample is 1 (`flashier::ldf(fit, type = "i")`), as in the figures. |
| `gsp_junction_group_loadings.tsv.gz` | Gene-level junction-group loadings on each GSP (F, with the factor scale absorbed). Rows: `junction_group` (`<gene>.k<factor>`, a factor of that gene's Poisson NMF); columns `GSP_1` ... |

## genome_wide_fits/ — per-gene Poisson NMF fits behind the flashier input

The genome-wide gene-level fits (Quetzal v0.1.1, fastTopics 0.6.192; up to k = 32 per gene) for the 6,895
genes that contribute at least one junction group to the flashier input, i.e. every gene behind a GSP.

- `genome_wide_fits_genes.tsv`: gene, chromosome (hg38), and the factors of that gene used as flashier junction groups.
- `genome_wide_fits_chr<N>.tar`: `<gene>/res.RDS` for each listed gene on that chromosome, a fastTopics Poisson NMF fit.
  Rows of `F` are junctions named `start-end` (hg38 coordinates on the gene's chromosome, as in the
  Snaptron tcgav2 index); rows of `L` are sample `rail_id`s; columns are factors `k1`, `k2`, ....
  Junction group `<gene>.k<j>` in `flashier/gsp_junction_group_loadings.tsv.gz` is factor `k<j>` of that
  gene's fit after `fastTopics::poisson2multinom()`.

The junction count matrices the fits were made from are not included; they are regenerated from the
public Snaptron tcgav2 index with the released code.

## leafcutter_ds/ — differential splicing for GSPs #10 (SF3B1), #13 (NKAP), #30 (YLPM1)

One folder per LeafCutter run (`leafcutter_ds` output, gzipped):
`<gene>_<n test>v<n control>` compares the top GSP-loading samples with MatchIt-matched controls (loading < 1e-4);
`<gene>_<n>v<n>_null` is the matched control-only run of the same size and cohort composition (both groups loading < 1e-4).
`ylpm1_6v18` is the YLPM1 run used for the SVM junction set.
The samples in every run, with GSP loadings and mutations, are in Supplementary Table 4.

- `leafcutter_ds_cluster_significance.txt.gz`: per intron cluster (`status`, `loglr`, `df`, `p`, `p.adjust`).
- `leafcutter_ds_effect_sizes.txt.gz`: per junction (`intron` = chr:start:end:cluster, `logef`, `control` / `test` PSI, `deltapsi`).

Coordinates are hg38 as reported by regtools/LeafCutter. Junctions were called significant when their cluster's
Benjamini–Hochberg-adjusted p-value was <= 0.05.
