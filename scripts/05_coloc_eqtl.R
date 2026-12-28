# Day 1 evening: colocalization of eQTL and T2D signals for MR-significant genes
source("00_config.R")
library(coloc)

mr_res     <- fread(file.path(RES, "mr_eqtl_t2d.csv")) %>% filter(fdr < FDR_CUTOFF)
loci_genes <- fread(file.path(RES, "t2d_loci_genes.csv"))
gene_pos   <- distinct(loci_genes, eqtl_id, chr, start_position, end_position)

info <- gwasinfo(c(T2D_ID, mr_res$eqtl_id))
t2d_info <- info[info$id == T2D_ID, ]
s_case <- t2d_info$ncase / (t2d_info$ncase + t2d_info$ncontrol)

region_dir <- file.path(RES, "coloc_regions")
dir.create(region_dir, showWarnings = FALSE)

run_one <- function(eid) {
  g <- gene_pos[gene_pos$eqtl_id == eid, ][1, ]
  region <- sprintf("%s:%d-%d", g$chr, max(1, g$start_position - 5e5), g$end_position + 5e5)
  a <- cached(file.path(region_dir, paste0(eid, ".rds")),
              associations(variants = region, id = c(eid, T2D_ID), proxies = 0))
  e <- a %>% filter(id == eid)    %>% distinct(rsid, .keep_all = TRUE)
  t <- a %>% filter(id == T2D_ID) %>% distinct(rsid, .keep_all = TRUE)
  m <- inner_join(e, t, by = "rsid", suffix = c(".e", ".t")) %>%
    mutate(beta.t = case_when(ea.t == ea.e & nea.t == nea.e ~ beta.t,
                              ea.t == nea.e & nea.t == ea.e ~ -beta.t,
                              TRUE ~ NA_real_),
           maf = pmin(eaf.e, 1 - eaf.e)) %>%
    filter(!is.na(beta.t), !is.na(se.e), !is.na(se.t), !is.na(maf), maf > 0)
  if (nrow(m) < 50) return(NULL)

  n_e <- suppressWarnings(median(as.numeric(m$n.e), na.rm = TRUE))
  if (!is.finite(n_e)) n_e <- info$sample_size[info$id == eid]

  d1 <- list(beta = m$beta.e, varbeta = m$se.e^2, snp = m$rsid,
             type = "quant", N = n_e, MAF = m$maf)
  d2 <- list(beta = m$beta.t, varbeta = m$se.t^2, snp = m$rsid,
             type = "cc", s = s_case)
  r <- suppressMessages(coloc.abf(d1, d2, p12 = 1e-5))$summary
  data.table(eqtl_id = eid, nsnps = r[["nsnps"]],
             PP.H3 = r[["PP.H3.abf"]], PP.H4 = r[["PP.H4.abf"]])
}

col <- rbindlist(lapply(mr_res$eqtl_id, function(eid) {
  tryCatch(run_one(eid), error = function(err) {
    message(eid, " failed: ", conditionMessage(err)); NULL
  })
}))

final <- mr_res %>%
  left_join(col, by = "eqtl_id") %>%
  mutate(supported = !is.na(PP.H4) & PP.H4 > COLOC_H4) %>%
  arrange(desc(supported), pval)

fwrite(final, file.path(RES, "day1_genes_mr_coloc.csv"))
cat("\nGenes with MR + coloc support (PP.H4 >", COLOC_H4, "):\n")
print(final %>% filter(supported) %>% select(gene, or, pval, fdr, PP.H4))
