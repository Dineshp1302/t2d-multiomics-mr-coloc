# Day 2 midday: T2D-relevant metabolites (UK Biobank Nightingale NMR, OpenGWAS met-d-*).
#   A. metabolite -> T2D        B. T2D -> metabolite (reverse)
#   C. supported/significant proteins from 07 -> metabolites
source("00_config.R"); source("00_helpers.R")

all_info <- cached(file.path(RES, "opengwas_gwasinfo.rds"), gwasinfo())
met_all  <- all_info %>% filter(startsWith(id, "met-d-")) %>% select(id, trait, sample_size)

targets <- c("branched-chain amino acids", "^leucine", "^isoleucine", "^valine",
             "^glucose", "^lactate", "^tyrosine", "^phenylalanine", "^alanine",
             "^glutamine", "^glycine", "^glycoprotein acetyls", "^total triglycerides",
             "^hdl cholesterol", "^ldl cholesterol", "^apolipoprotein b",
             "^apolipoprotein a1", "^citrate", "^3-hydroxybutyrate", "^acetoacetate")
met <- met_all %>%
  filter(grepl(paste(targets, collapse = "|"), trait, ignore.case = TRUE),
         !grepl("ratio|percentage| to | in ", trait, ignore.case = TRUE)) %>%
  distinct(trait, .keep_all = TRUE)
cat("Metabolites selected:", nrow(met), "\n"); print(as.data.frame(met))
if (!nrow(met)) {
  print(head(met_all$trait, 60))
  stop("No met-d traits matched the target list: send this output to adjust the names.")
}
fwrite(met, file.path(RES, "metabolites_selected.csv"))
log_dataset_ids(met$id)
met_methods <- c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode")

# A. Metabolite -> T2D
met_exp <- cached(file.path(RES, "met_instruments.rds"),
                  extract_instruments(met$id, p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000))
met_out <- cached(file.path(RES, "t2d_outcome_for_met.rds"),
                  extract_outcome_data(unique(met_exp$SNP), T2D_ID, proxies = TRUE))
dat_a <- harmonise_data(met_exp, met_out)
fwd <- mr(dat_a, method_list = met_methods) %>% generate_odds_ratios()
fwd_ivw <- fwd %>% filter(method == "Inverse variance weighted") %>%
  mutate(fdr = p.adjust(pval, method = "BH"))
fwd_sens <- fwd %>% filter(method != "Inverse variance weighted") %>%
  select(id.exposure, method, b, pval) %>%
  tidyr::pivot_wider(names_from = method, values_from = c(b, pval))
fwd_tab <- fwd_ivw %>%
  left_join(mr_pleiotropy_test(dat_a) %>% select(id.exposure, egger_intercept_p = pval),
            by = "id.exposure") %>%
  left_join(fwd_sens, by = "id.exposure") %>%
  left_join(met %>% select(id, metabolite = trait), by = c("id.exposure" = "id")) %>%
  arrange(pval)
fwrite(fwd_tab, file.path(RES, "day2_metabolite_to_t2d.csv"))
cat("\nA. Metabolite -> T2D (IVW):\n")
print(as.data.frame(fwd_tab %>% select(metabolite, nsnp, or, or_lci95, or_uci95, pval, fdr, egger_intercept_p)))

# B. T2D -> metabolite (effect per unit increase in log-odds of T2D)
t2d_exp <- readRDS(file.path(RES, "t2d_instruments.rds"))
rev_out <- cached(file.path(RES, "met_outcome_for_t2d.rds"),
                  extract_outcome_data(t2d_exp$SNP, met$id, proxies = TRUE))
dat_b <- harmonise_data(t2d_exp, rev_out)
rev <- mr(dat_b, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
rev_tab <- rev %>% filter(method == "Inverse variance weighted") %>%
  mutate(fdr = p.adjust(pval, method = "BH"),
         lci95 = b - 1.96 * se, uci95 = b + 1.96 * se) %>%
  left_join(rev %>% filter(method == "Weighted median") %>% select(id.outcome, wm_b = b, wm_p = pval),
            by = "id.outcome") %>%
  left_join(met %>% select(id, metabolite = trait), by = c("id.outcome" = "id")) %>%
  arrange(pval)
fwrite(rev_tab, file.path(RES, "day2_t2d_to_metabolite.csv"))
cat("\nB. T2D -> metabolite (IVW, SD per log-odds T2D):\n")
print(as.data.frame(rev_tab %>% select(metabolite, nsnp, b, lci95, uci95, pval, fdr, wm_p)))

# C. Protein -> metabolite, for proteins supported (or FDR-significant) in 07
pf <- file.path(RES, "day2_protein_mr_coloc.csv")
if (file.exists(pf)) {
  prot_res <- fread(pf)
  keep <- prot_res %>% filter(supported | fdr < FDR_CUTOFF) %>% pull(prot_id) %>% unique()
  if (length(keep)) {
    pexp <- readRDS(file.path(RES, "pqtl_cis_instruments.rds")) %>% filter(id.exposure %in% keep)
    pout <- cached(file.path(RES, paste0("met_outcome_for_proteins_", length(keep), ".rds")),
                   extract_outcome_data(unique(pexp$SNP), met$id, proxies = TRUE))
    pm <- mr_wald_or_ivw(harmonise_data(pexp, pout)) %>%
      left_join(distinct(prot_res, prot_id, gene, protein), by = c("id.exposure" = "prot_id")) %>%
      left_join(met %>% select(id, metabolite = trait), by = c("id.outcome" = "id")) %>%
      select(gene, protein, metabolite, method, nsnp, b, se, pval, fdr) %>% arrange(pval)
    fwrite(pm, file.path(RES, "day2_protein_to_metabolite.csv"))
    cat("\nC. Protein -> metabolite (top 20):\n"); print(as.data.frame(head(pm, 20)))
  } else cat("\nC. Skipped: no protein passed FDR in 07.\n")
} else cat("\nC. Skipped: run 07 first.\n")
