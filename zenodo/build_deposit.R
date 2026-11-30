# Stage the Zenodo deposit named in the manuscript's Data availability:
#   genome-wide splicing programs (the flashier fit, plus its per-sample scores
#   and gene-level junction-group loadings as plain tables) and the LeafCutter
#   differential-splicing output for every GSP comparison and its matched
#   control-only (null) run.
#
# Output (outside the repo; ~4 GB): $ZENODO_OUT, default
#   <quetzal_code>/../zenodo_deposit/
#     flashier/softimpute_flash_300_qc_filtered.RDS      (hard link to the fit)
#     flashier/gsp_sample_scores.tsv.gz                  (samples x GSPs, L)
#     flashier/gsp_junction_group_loadings.tsv.gz        (junction groups x GSPs, F)
#     leafcutter_ds/<run>/leafcutter_ds_{cluster_significance,effect_sizes}.txt.gz
#     README.md
#
# Loading the 3.5 GB RDS needs ~20 GB RAM: run on a compute node
# (zenodo/build_deposit.sbatch).
if (!exists("QROOT")) QROOT <- local({ d <- normalizePath(getwd())   # quetzal_code root
  while (!file.exists(file.path(d, ".quetzal_root"))) { if (dirname(d) == d) stop("run from inside quetzal_code/"); d <- dirname(d) }
  d })
suppressPackageStartupMessages({ library(data.table) })

OUT <- Sys.getenv("ZENODO_OUT", file.path(dirname(QROOT), "zenodo_deposit"))
RDS <- file.path(QROOT, "quetzal_runs/genome_wide/softimpute_flash_300_qc_filtered.RDS")
DS  <- file.path(QROOT, "leafcutter_analyses/diff_splicing")
dir.create(file.path(OUT, "flashier"), recursive = TRUE, showWarnings = FALSE)

# ---- flashier fit + plain-table exports ---------------------------------
rds_out <- file.path(OUT, "flashier", basename(RDS))
if (!file.exists(rds_out)) {
  ok <- file.link(normalizePath(RDS), rds_out)          # same filesystem: no 3.5 GB copy
  if (!ok) file.copy(normalizePath(RDS), rds_out)
}
fit <- readRDS(RDS)
# Same normalisation as the figures: ldf(type = "i") scales each GSP's sample
# scores so the highest-loading sample is 1; the scale D is absorbed into F.
ldf <- flashier::ldf(fit, type = "i")
L <- ldf$L
F <- ldf$F %*% diag(ldf$D, nrow = length(ldf$D))
colnames(L) <- colnames(F) <- paste0("GSP_", seq_len(ncol(L)))
stopifnot(!is.null(rownames(L)), !is.null(rownames(F)))
fwrite(data.table(rail_id = rownames(L), L), file.path(OUT, "flashier", "gsp_sample_scores.tsv.gz"), sep = "\t")
fwrite(data.table(junction_group = rownames(F), F),
       file.path(OUT, "flashier", "gsp_junction_group_loadings.tsv.gz"), sep = "\t")
cat(sprintf("[deposit] L %d samples x %d GSPs; F %d junction groups\n", nrow(L), ncol(L), nrow(F)))
rm(fit, ldf); invisible(gc())

# ---- LeafCutter differential-splicing output -----------------------------
runs <- c(file.path(DS, "results", list.files(file.path(DS, "results"))),
          file.path(DS, "control_results", list.files(file.path(DS, "control_results"))))
runs <- runs[grepl("^(sf3b1|nkap|ylpm1)_[0-9]+v[0-9]+$", basename(runs))]
for (r in runs) {
  tag <- paste0(basename(r), if (basename(dirname(r)) == "control_results") "_null" else "")
  od  <- file.path(OUT, "leafcutter_ds", tag); dir.create(od, recursive = TRUE, showWarnings = FALSE)
  for (f in c("leafcutter_ds_cluster_significance.txt", "leafcutter_ds_effect_sizes.txt")) {
    src <- file.path(r, f); stopifnot(file.exists(src))
    con <- gzfile(file.path(od, paste0(f, ".gz")), "w"); writeLines(readLines(src), con); close(con)
  }
}
cat(sprintf("[deposit] %d LeafCutter runs -> %s\n", length(runs), file.path(OUT, "leafcutter_ds")))
file.copy(file.path(QROOT, "zenodo", "DEPOSIT_README.md"), file.path(OUT, "README.md"), overwrite = TRUE)
cat("[deposit] done:", OUT, "\n")
