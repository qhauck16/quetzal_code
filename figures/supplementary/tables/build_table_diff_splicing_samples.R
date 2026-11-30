# Supplementary table: every TCGA sample used in each GSP differential-splicing
# comparison (SF3B1 / NKAP / YLPM1 x 10v30, 20v60, 30v90, plus YLPM1 6v18) and
# in each matched control-only (null) run, test and control, with the GSP
# loading, the GSP-relevant mutations and the GDC file used. Built from the LeafCutter sample sheets that
# were actually run (results/<gene>_<comp>/leaf_pheno_data.txt), so it records
# what was analysed, not what a selection script would pick today.
#
# Mutations: annotated_mutations = PanCanAtlas/GDC calls in the GSP's genes as
# used in the figures (SF3B1 + SUGP1; NKAP, PRPF8, FAM50A, SLU7; YLPM1 LoF);
# recalled_wxs / recalled_rnaseq = targeted re-calling (Supplementary Table 2).
# Excel: write_xlsx_multi.py puts each comparison on its own sheet.
# Columns: comparison, run_type, gsp, role, rail_id, tcga_barcode, project, GSP loading
# (normalised flashier L, as in the figures), matching covariates (mean read
# length, FFPE), GDC file_id / filename / md5, and download_source:
#   "planned"  -- in download/sample_plan.tsv
#   "earlier"  -- downloaded in earlier exploratory analyses and matched from the
#                 on-disk pool (control slots only)
# Any cwd.
if (!exists("QROOT")) QROOT <- local({ d <- normalizePath(getwd())   # quetzal_code root
  while (!file.exists(file.path(d, ".quetzal_root"))) { if (dirname(d) == d) stop("run from inside quetzal_code/"); d <- dirname(d) }
  d })
suppressPackageStartupMessages({ library(yaml); library(data.table); library(tidyverse) })
DS  <- dirname(file.path(QROOT, "leafcutter_analyses/diff_splicing/unified_results"))                      # .../diff_splicing
FIG <- file.path(QROOT, "figures")
source(file.path(FIG, "scripts/vt_paths.R"))
OUT <- file.path(FIG, "supplementary/out/tables"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

GSP <- c(sf3b1 = 10, nkap = 13, ylpm1 = 30)
load_tab <- list(sf3b1 = "SF3B1_full_plus_variants", nkap = "NKAP_full_plus_variants",
                 ylpm1 = "YLPM1_full_plus_variants")

run_dirs <- function(sub) {
  d <- list.dirs(file.path(DS, sub), recursive = FALSE)
  d[grepl("^(sf3b1|nkap|ylpm1)_[0-9]+v[0-9]+$", basename(d))]
}
read_run <- function(d, run_type) {
  p <- fread(file.path(d, "leaf_pheno_data.txt"), header = FALSE)
  data.table(comparison = basename(d), run_type = run_type, gene = sub("_.*", "", basename(d)),
             role = ifelse(p$V2 == "control", "control", "test"),
             rail_id = as.integer(sub("\\..*", "", p$V1)))
}
used <- rbind(rbindlist(lapply(run_dirs("results"), read_run, run_type = "GSP-high vs matched controls")),
              rbindlist(lapply(run_dirs("control_results"), read_run,
                               run_type = "control-only (null): low-loading vs low-loading")))
used[, gsp := paste0("GSP #", GSP[gene])]

na_join <- function(...) {          # paste non-missing pieces with ", "
  m <- cbind(...); m[is.na(m) | m == "NA" | m == ""] <- NA
  apply(m, 1, function(r) { r <- r[!is.na(r)]; if (length(r)) paste(gsub(",", ", ", r), collapse = ", ") else "" })
}
annot_mut <- function(g, x) switch(g,
  sf3b1 = na_join(x$gene_mutation, ifelse(is.na(x$SUGP1_mutation) | x$SUGP1_mutation == "NA",
                                          NA, paste0("SUGP1:", x$SUGP1_mutation))),
  nkap  = na_join(x$gene_mutation),
  ylpm1 = na_join(ifelse(is.na(x$proteinChange) | x$proteinChange == "NA", NA,
                         paste0(x$hugoGeneSymbol, ":", x$proteinChange))))
loads <- rbindlist(lapply(names(load_tab), function(g) {
  x <- fread(vt_path(load_tab[[g]]), data.table = FALSE)
  data.table(gene = g, rail_id = as.integer(x$rail_id), gsp_loading = x[[paste0("k", GSP[g])]],
             annotated_mutations = annot_mut(g, x),
             recalled_wxs = na_join(x$wxs_mutation), recalled_rnaseq = na_join(x$rnaseq_mutation))
}))
meta <- fread(file.path(QROOT, "inputs/tcga_v2_samples.tsv"), data.table = FALSE) %>%
  transmute(rail_id = as.integer(rail_id), project = gdc_cases.project.project_id,
            mean_read_length = avg_len,
            ffpe = ifelse(is.na(gdc_cases.samples.is_ffpe), FALSE, gdc_cases.samples.is_ffpe))
# GDC file per sample. used_bams.rail_map.tsv indexes two relabelled BAMs
# under their original rail_id; translate through bam_relabel and use the
# barcode verified on disk (aliquot_on_disk). Re-downloaded BAMs are in
# the rerun rail_map.
relab <- fread(file.path(DS, "download/bam_relabel_2026-09-25.tsv"), data.table = FALSE) %>%
  filter(action == "relabel") %>% transmute(old = as.integer(old_rail_id), new = as.integer(true_rail_id))
rmap <- fread(file.path(DS, "download/used_bams.rail_map.tsv"), data.table = FALSE) %>%
  transmute(rail_id = as.integer(rail_id), tcga_barcode = aliquot_on_disk, gdc_file_id = file_id,
            gdc_filename = filename, md5) %>%
  mutate(rail_id = ifelse(rail_id %in% relab$old, relab$new[match(rail_id, relab$old)], rail_id))
rr <- fread(file.path(DS, "download/rerun_2026-10-05.rail_map.tsv"), data.table = FALSE) %>%
  transmute(rail_id = as.integer(rail_id), tcga_barcode = barcode, gdc_file_id = file_id,
            gdc_filename = filename, md5 = NA_character_)
rmap <- bind_rows(rr, rmap %>% filter(!rail_id %in% rr$rail_id)) %>% distinct(rail_id, .keep_all = TRUE)
# Samples used only in the control-only (null) runs whose BAM was downloaded as a
# case or control for ANOTHER GSP are not in either rail_map: take the barcode
# from tcga_v2_samples and the GDC file from the GDC cohort metadata the
# downloads were made from (aliquot -> genomic RNA-seq BAM), keeping only
# aliquots with exactly one such BAM.
gdc_meta <- jsonlite::fromJSON(file.path(DS, "download/metadata.cohort.2026-04-20.json"), flatten = TRUE)
gdc_meta <- gdc_meta[gdc_meta$data_format == "BAM" & grepl("rna_seq.genomic.gdc_realn.bam$", gdc_meta$file_name), ]
gdc_api <- data.frame(aliquot = vapply(gdc_meta$associated_entities, function(e) e$entity_submitter_id[1], ""),
                      file_id = gdc_meta$file_id, filename = gdc_meta$file_name, md5 = gdc_meta$md5sum) %>%
  group_by(aliquot) %>% filter(n() == 1) %>% ungroup()
inv <- fread(file.path(DS, "download/bam_inventory.tsv"), data.table = FALSE)
bc  <- fread(file.path(QROOT, "inputs/tcga_v2_samples.tsv"), data.table = FALSE) %>%
  transmute(rail_id = as.integer(rail_id), tcga_barcode)
extra <- bc %>% filter(rail_id %in% inv$rail_id, !rail_id %in% rmap$rail_id) %>%
  inner_join(gdc_api %>% transmute(tcga_barcode = aliquot, gdc_file_id = file_id,
                                   gdc_filename = filename, md5), by = "tcga_barcode")
rmap <- bind_rows(rmap, extra)
plan <- fread(file.path(DS, "download/sample_plan.tsv"), data.table = FALSE)

tab <- used %>% as_tibble() %>%
  left_join(loads, by = c("gene", "rail_id")) %>%
  left_join(meta, by = "rail_id") %>%
  left_join(rmap, by = "rail_id") %>%
  mutate(download_source = ifelse(rail_id %in% plan$rail_id, "planned", "earlier"),
         # ylpm1_6v18: the YLPM1 SVM's junction run (cases = the 6 P samples).
         comparison = factor(comparison, levels = c(paste0(rep(c("sf3b1", "nkap", "ylpm1"), each = 3), "_",
                                                           c("10v30", "20v60", "30v90")), "ylpm1_6v18")),
         run_type = factor(run_type, levels = c("GSP-high vs matched controls",
                                                "control-only (null): low-loading vs low-loading"))) %>%
  arrange(run_type, comparison, desc(role == "test"), desc(gsp_loading)) %>%
  mutate(comparison = as.character(comparison), run_type = as.character(run_type),
         # one Excel sheet per run, e.g. "SF3B1 20v60" and its null run "SF3B1 20v60 null"
         sheet = paste0(toupper(sub("_.*", "", comparison)), " ", sub(".*_", "", comparison),
                        ifelse(grepl("^control-only", run_type), " null", ""))) %>%
  select(sheet, comparison, run_type, gsp, role, rail_id, tcga_barcode, project, gsp_loading,
         annotated_mutations, recalled_wxs, recalled_rnaseq,
         mean_read_length, ffpe, download_source, gdc_file_id, gdc_filename, md5)

# A few null-run-only samples were BAMs from earlier downloads with no recorded
# GDC file: barcode from tcga_v2_samples, file columns left blank.
tab <- tab %>% mutate(tcga_barcode = coalesce(tcga_barcode, bc$tcga_barcode[match(rail_id, bc$rail_id)]))
cat(sprintf("[table] %d rows (%d samples) without a recorded GDC file, all in null runs\n",
            sum(is.na(tab$gdc_file_id)), n_distinct(tab$rail_id[is.na(tab$gdc_file_id)])))
stopifnot(!anyNA(tab$comparison), !anyNA(tab$tcga_barcode), !anyNA(tab$gsp_loading),
          all(!is.na(tab$gdc_file_id) | grepl("^control-only", tab$run_type)))
fwrite(tab, file.path(OUT, "STable_diff_splicing_samples.tsv"), sep = "\t", quote = FALSE)
s <- tab %>% count(run_type, comparison, role, download_source) %>% pivot_wider(names_from = c(role, download_source),
                                                                      values_from = n, values_fill = 0)
print(as.data.frame(s))
cat(sprintf("[table] %d rows, %d unique samples -> %s\n", nrow(tab), n_distinct(tab$rail_id),
            file.path(OUT, "STable_diff_splicing_samples.tsv")))
