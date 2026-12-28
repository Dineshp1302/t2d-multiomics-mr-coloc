# Day 1 afternoon: MR of blood gene expression (eQTLGen) on T2D
source("00_config.R")
loci_genes <- fread(file.path(RES, "t2d_loci_genes.csv"))
ids <- unique(loci_genes$eqtl_id)

# 1. cis-eQTL instruments, fetched in chunks so a rate-limit pause loses little work
chunk_dir <- file.path(RES, "eqtl_instrument_chunks")
dir.create(chunk_dir, showWarnings = FALSE)
chunks <- split(ids, ceiling(seq_along(ids) / 20))
exp <- rbindlist(lapply(seq_along(chunks), function(i) {
  f <- file.path(chunk_dir, sprintf("chunk_%03d.rds", i))
  cached(f, {
    cat("Fetching instruments, chunk", i, "of", length(chunks), "\n")
    extract_instruments(chunks[[i]], p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000)
  })
}), fill = TRUE)

# 2. Keep cis instruments (within 1 Mb of the gene) with F-statistic > 10
gene_pos <- distinct(loci_genes, eqtl_id, ensembl_gene_id, external_gene_name,
                     chr, start_position, end_position)
exp <- exp %>%
  inner_join(gene_pos, by = c("id.exposure" = "eqtl_id")) %>%
  filter(as.character(chr.exposure) == as.character(chr),
         pos.exposure >= start_position - 1e6, pos.exposure <= end_position + 1e6,
         (beta.exposure / se.exposure)^2 > 10)
cat("Genes with valid cis-instruments:", n_distinct(exp$id.exposure), "\n")

# 3. Look up those SNPs in the T2D GWAS and harmonise alleles
out <- cached(file.path(RES, "t2d_outcome_for_eqtl.rds"),
              extract_outcome_data(unique(exp$SNP), T2D_ID, proxies = TRUE))
dat <- harmonise_data(exp, out)
saveRDS(dat, file.path(RES, "eqtl_t2d_harmonised.rds"))

# 4. Wald ratio for 1-SNP genes, IVW for multi-SNP genes; FDR across genes
res <- mr(dat, method_list = c("mr_wald_ratio", "mr_ivw")) %>%
  group_by(id.exposure) %>%
  filter(if (any(nsnp > 1)) method == "Inverse variance weighted" else TRUE) %>%
  ungroup() %>%
  generate_odds_ratios() %>%
  mutate(fdr = p.adjust(pval, method = "BH")) %>%
  left_join(gene_pos, by = c("id.exposure" = "eqtl_id")) %>%
  select(gene = external_gene_name, eqtl_id = id.exposure, method, nsnp,
         b, se, or, or_lci95, or_uci95, pval, fdr) %>%
  arrange(pval)

fwrite(res, file.path(RES, "mr_eqtl_t2d.csv"))
cat("Genes tested:", nrow(res), "| FDR <", FDR_CUTOFF, ":", sum(res$fdr < FDR_CUTOFF), "\n")
print(head(res, 20))
