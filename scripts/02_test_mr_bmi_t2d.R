# Pipeline sanity check: BMI -> type 2 diabetes is a well-established causal
# effect, so a clearly positive IVW estimate means everything is wired up.
# Requires an OpenGWAS token: put OPENGWAS_JWT=<token> in ~/.Renviron
.libPaths(c(file.path(Sys.getenv("HOME"), "R", "library"), .libPaths()))
suppressPackageStartupMessages({ library(TwoSampleMR); library(ieugwasr) })

if (Sys.getenv("OPENGWAS_JWT") == "")
  stop("No OPENGWAS_JWT found. Get a token at https://api.opengwas.io and add it to ~/.Renviron")

out_dir <- "/scratch/pradhan.din/qtl_mr/results/mr"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

exposure_id <- "ieu-b-40"           # BMI (GIANT/UKB)
outcome_id  <- "ebi-a-GCST006867"   # Type 2 diabetes (Xue et al. 2018)

exp <- extract_instruments(exposure_id, p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000)
cat("Instruments:", nrow(exp), "\n")

out <- extract_outcome_data(snps = exp$SNP, outcomes = outcome_id)
dat <- harmonise_data(exp, out)

res  <- mr(dat, method_list = c("mr_ivw", "mr_egger_regression",
                                "mr_weighted_median", "mr_weighted_mode"))
het  <- mr_heterogeneity(dat)
pleio <- mr_pleiotropy_test(dat)
print(generate_odds_ratios(res)[, c("method", "nsnp", "or", "or_lci95", "or_uci95", "pval")])

write.csv(generate_odds_ratios(res), file.path(out_dir, "test_bmi_t2d_mr.csv"), row.names = FALSE)
write.csv(het,   file.path(out_dir, "test_bmi_t2d_heterogeneity.csv"), row.names = FALSE)
write.csv(pleio, file.path(out_dir, "test_bmi_t2d_egger_intercept.csv"), row.names = FALSE)

pdf(file.path(out_dir, "test_bmi_t2d_plots.pdf"))
print(mr_scatter_plot(res, dat)[[1]])
print(mr_funnel_plot(mr_singlesnp(dat))[[1]])
dev.off()
cat("Done. Results in", out_dir, "\n")
