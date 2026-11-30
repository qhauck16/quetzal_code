# Add the genome-wide per-gene Poisson NMF fits to the data deposit: the
# res.RDS of every gene that contributes at least one junction group (column)
# to the flashier input, i.e. every gene behind a GSP (6,895 genes). The gene
# list comes from the flashier object's junction-group names (<gene>.k<j>), so
# no fit has to be opened to choose them. Fits only; the count matrices
# (dat.tsv) are regenerable from Snaptron.
#
# Output in $ZENODO_OUT (default <quetzal_code>/../zenodo_deposit/):
#   genome_wide_fits/genes.tsv     gene, chromosome, junction groups used in flashier
#   genome_wide_fits/chr<N>.tar    <gene>/res.RDS for that chromosome
# Run after build_deposit.R (reads its gsp_junction_group_loadings.tsv.gz).
if (!exists("QROOT")) QROOT <- local({ d <- normalizePath(getwd())   # quetzal_code root
  while (!file.exists(file.path(d, ".quetzal_root"))) { if (dirname(d) == d) stop("run from inside quetzal_code/"); d <- dirname(d) }
  d })
suppressPackageStartupMessages({ library(data.table) })

DEP <- Sys.getenv("ZENODO_OUT", file.path(dirname(QROOT), "zenodo_deposit"))
OUT <- file.path(DEP, "genome_wide_fits")
GW  <- file.path(QROOT, "quetzal_runs/genome_wide")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

groups <- fread(file.path(DEP, "flashier", "gsp_junction_group_loadings.tsv.gz"), select = 1)[[1]]
used   <- data.table(gene = sub("\\.k[0-9]+$", "", groups), group = groups)[
  , .(junction_groups = paste(sub(".*\\.", "", group), collapse = ",")), by = gene]

chrs <- paste0("chr", c(1:22, "X"))
where <- rbindlist(lapply(chrs, function(chr) {
  d <- file.path(GW, chr, "FastTopics_output")
  if (!dir.exists(d)) return(NULL)
  data.table(gene = basename(list.dirs(d, recursive = FALSE)), chromosome = chr)
}))
keep <- merge(used, where, by = "gene", all.x = TRUE)
stopifnot(!anyNA(keep$chromosome),
          all(file.exists(file.path(GW, keep$chromosome, "FastTopics_output", keep$gene, "res.RDS"))))
setcolorder(keep, c("gene", "chromosome", "junction_groups"))
cat(sprintf("[fits] %d genes (%d junction groups)\n", nrow(keep), length(groups)))
fwrite(keep, file.path(OUT, "genes.tsv"), sep = "\t")

# One uncompressed tar per chromosome (RDS files are already compressed).
for (chr in unique(keep$chromosome)) {
  genes <- keep$gene[keep$chromosome == chr]
  lst <- tempfile(); writeLines(file.path(genes, "res.RDS"), lst)
  # entries are <gene>/res.RDS; -h follows symlinked fit directories
  st <- system2("tar", c("-chf", shQuote(file.path(OUT, paste0(chr, ".tar"))),
                         "-C", shQuote(file.path(GW, chr, "FastTopics_output")), "-T", lst))
  stopifnot(st == 0)
}
cat("[fits] done:", OUT, "\n")
