# Installs everything for the 2-day pipeline (now includes biomaRt for gene coordinates).
lib <- file.path(Sys.getenv("HOME"), "R", "library")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
options(repos = c(MRCIEU = "https://mrcieu.r-universe.dev",
                  CRAN   = "https://cloud.r-project.org"))

pkgs <- c("TwoSampleMR", "ieugwasr", "coloc", "susieR", "data.table",
          "dplyr", "ggplot2", "BiocManager")
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing, lib = lib, Ncpus = 4)
if (!requireNamespace("biomaRt", quietly = TRUE))
  BiocManager::install("biomaRt", lib = lib, update = FALSE, ask = FALSE)

for (p in c(pkgs, "biomaRt"))
  cat(sprintf("%-15s %s\n", p, if (requireNamespace(p, quietly = TRUE)) "OK" else "FAILED"))
