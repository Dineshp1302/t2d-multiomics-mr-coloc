# Checks WHY most genes gave PP.H3 (distinct causal variants) rather than PP.H4.
# For each gene: the top eQTL SNP, the top T2D SNP in the same region, and the LD (r2)
# between them in 1000 Genomes Europeans. Uses the region files 05 already saved.
source("00_config.R")

final   <- fread(file.path(RES, "day1_genes_mr_coloc.csv"))
reg_dir <- file.path(RES, "coloc_regions")

diag <- rbindlist(lapply(final$eqtl_id, function(eid) {
  f <- file.path(reg_dir, paste0(eid, ".rds"))
  if (!file.exists(f)) return(NULL)
  a <- readRDS(f) %>% mutate(p = as.numeric(p))
  e <- a %>% filter(id == eid)    %>% arrange(p) %>% slice(1)
  t <- a %>% filter(id == T2D_ID) %>% arrange(p) %>% slice(1)
  if (!nrow(e) || !nrow(t)) return(NULL)

  r2 <- if (e$rsid == t$rsid) 1 else tryCatch({
    ld <- ld_matrix(c(e$rsid, t$rsid), pop = "EUR")
    if (all(dim(ld) == 2)) ld[1, 2]^2 else NA_real_
  }, error = function(err) NA_real_)

  data.table(eqtl_id = eid,
             top_eqtl_snp = e$rsid, eqtl_p = e$p,
             top_t2d_snp  = t$rsid, t2d_p  = t$p,
             ld_r2 = round(r2, 3))
}))

out <- final %>%
  select(gene, eqtl_id, nsnp, or, fdr, PP.H3, PP.H4) %>%
  left_join(diag, by = "eqtl_id") %>%
  mutate(interpretation = case_when(
    PP.H4 > COLOC_H4               ~ "colocalizes: shared causal variant",
    !is.na(ld_r2) & ld_r2 < 0.5    ~ "different signals: MR hit driven by LD",
    !is.na(ld_r2) & ld_r2 >= 0.8   ~ "top SNPs in high LD: check for secondary eQTL signals",
    TRUE                           ~ "unclear: inspect region"
  )) %>%
  arrange(desc(PP.H4))

fwrite(out, file.path(RES, "day1_coloc_diagnostics.csv"))
print(out %>% select(gene, PP.H4, top_eqtl_snp, top_t2d_snp, ld_r2, interpretation), n = Inf)
print(table(out$interpretation))
