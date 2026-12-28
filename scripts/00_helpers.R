# Shared Day 2 helpers: colocalization with T2D, and logging dataset IDs for citations.
suppressPackageStartupMessages(library(coloc))

t2d_case_fraction <- function() {
  i <- gwasinfo(T2D_ID)
  i$ncase / (i$ncase + i$ncontrol)
}

# Colocalization between one quantitative exposure (eQTL/pQTL) and T2D in a region
# around a gene. Regional data are cached in region_dir, so re-runs resume.
coloc_with_t2d <- function(exp_id, chr, start, end, region_dir, s_case,
                           n_fallback = NA, pad = 5e5) {
  dir.create(region_dir, showWarnings = FALSE, recursive = TRUE)
  region <- sprintf("%s:%d-%d", chr, max(1, round(start - pad)), round(end + pad))
  a <- cached(file.path(region_dir, paste0(exp_id, ".rds")),
              associations(variants = region, id = c(exp_id, T2D_ID), proxies = 0))
  if (is.null(a) || !nrow(a)) return(NULL)
  e <- a %>% filter(id == exp_id) %>% distinct(rsid, .keep_all = TRUE)
  t <- a %>% filter(id == T2D_ID) %>% distinct(rsid, .keep_all = TRUE)
  m <- inner_join(e, t, by = "rsid", suffix = c(".e", ".t")) %>%
    mutate(beta.t = case_when(ea.t == ea.e & nea.t == nea.e ~ beta.t,
                              ea.t == nea.e & nea.t == ea.e ~ -beta.t,
                              TRUE ~ NA_real_),
           eaf  = coalesce(as.numeric(eaf.e), as.numeric(eaf.t)),
           maf  = pmin(eaf, 1 - eaf)) %>%
    filter(!is.na(beta.t), !is.na(se.e), !is.na(se.t), !is.na(maf), maf > 0)
  if (nrow(m) < 50) return(NULL)

  n_e <- suppressWarnings(median(as.numeric(m$n.e), na.rm = TRUE))
  if (!is.finite(n_e)) n_e <- n_fallback

  d1 <- list(beta = m$beta.e, varbeta = m$se.e^2, snp = m$rsid,
             type = "quant", N = n_e, MAF = m$maf)
  d2 <- list(beta = m$beta.t, varbeta = m$se.t^2, snp = m$rsid,
             type = "cc", s = s_case)
  r <- suppressMessages(coloc.abf(d1, d2, p12 = 1e-5))$summary
  data.table(exposure_id = exp_id, nsnps = r[["nsnps"]],
             PP.H3 = r[["PP.H3.abf"]], PP.H4 = r[["PP.H4.abf"]])
}

# Record dataset IDs so 99_data_sources.R can build the citation table.
log_dataset_ids <- function(ids) {
  f <- file.path(RES, "extra_dataset_ids.txt")
  old <- if (file.exists(f)) readLines(f) else character()
  writeLines(sort(unique(c(old, ids))), f)
}

# Wald ratio for single-SNP exposures, IVW otherwise; FDR across exposures.
mr_wald_or_ivw <- function(dat) {
  mr(dat, method_list = c("mr_wald_ratio", "mr_ivw")) %>%
    group_by(id.exposure, id.outcome) %>%
    filter(if (any(nsnp > 1)) method == "Inverse variance weighted" else TRUE) %>%
    ungroup() %>%
    mutate(fdr = p.adjust(pval, method = "BH"))
}
