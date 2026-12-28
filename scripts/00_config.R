# Shared settings, sourced by every script. Run scripts from the scripts/ folder.
.libPaths(c(file.path(Sys.getenv("HOME"), "R", "library"), .libPaths()))
suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(data.table); library(dplyr)
})
if (Sys.getenv("OPENGWAS_JWT") == "")
  stop("OPENGWAS_JWT missing: add OPENGWAS_JWT=<token> to ~/.Renviron and restart R")

PROJ <- "/scratch/pradhan.din/qtl_mr"
RES  <- file.path(PROJ, "results")
dir.create(RES, recursive = TRUE, showWarnings = FALSE)

T2D_ID      <- "ebi-a-GCST006867"  # Type 2 diabetes, Xue et al. 2018 (European)
N_LOCI      <- 20                  # strongest independent T2D loci to study
GENE_WINDOW <- 5e5                 # genes within +/- 500 kb of a lead SNP
FDR_CUTOFF  <- 0.05
COLOC_H4    <- 0.8

# Run an expensive API call once and reuse the saved result afterwards.
# Delete the .rds file to force a re-download.
cached <- function(path, expr) {
  if (file.exists(path)) return(readRDS(path))
  x <- expr
  saveRDS(x, path)
  x
}
