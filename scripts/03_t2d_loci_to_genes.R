
# Day 1 morning: strongest T2D loci -> nearby protein-coding genes -> eQTLGen IDs
source("00_config.R")

# 1. Independent genome-wide significant T2D SNPs
t2d <- cached(file.path(RES, "t2d_instruments.rds"),
              extract_instruments(T2D_ID, p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000))
cat("Independent T2D signals:", nrow(t2d), "\n")

loci <- t2d %>%
  arrange(pval.exposure) %>%
  slice_head(n = N_LOCI) %>%
  transmute(lead_snp = SNP, chr = as.character(chr.exposure),
            pos = as.numeric(pos.exposure), t2d_beta = beta.exposure,
            t2d_p = pval.exposure)

# 2 + 3. Protein-coding genes overlapping the window around each lead SNP,
# from the Ensembl GRCh37 REST API (same build as eQTLGen/OpenGWAS).
# Replaces biomaRt, whose GRCh37 BioMart endpoint returned HTTP 405.
genes_near <- function(chr, pos) {
  url <- sprintf(paste0("https://grch37.rest.ensembl.org/overlap/region/human/%s:%d-%d",
                        "?feature=gene;biotype=protein_coding;content-type=application/json"),
                 chr, max(1, pos - GENE_WINDOW), pos + GENE_WINDOW)
  g <- jsonlite::fromJSON(url)
  Sys.sleep(0.2)  # stay well under Ensembl's request limit
  if (length(g) == 0 || !"id" %in% names(g)) return(NULL)
  data.frame(ensembl_gene_id = g$id,
             external_gene_name = if (is.null(g$external_name)) NA else g$external_name,
             start_position = g$start, end_position = g$end)
}

gene_dir <- file.path(RES, "ensembl_regions")
dir.create(gene_dir, showWarnings = FALSE)
loci_genes <- bind_rows(lapply(seq_len(nrow(loci)), function(i) {
  g <- cached(file.path(gene_dir, paste0(loci$lead_snp[i], ".rds")),
              genes_near(loci$chr[i], loci$pos[i]))
  if (is.null(g)) return(NULL)
  cbind(loci[i, ], g)
})) %>%
  mutate(eqtl_id = paste0("eqtl-a-", ensembl_gene_id))

# 4. Keep genes that actually have an eQTLGen dataset in OpenGWAS
all_info <- cached(file.path(RES, "opengwas_gwasinfo.rds"), gwasinfo())
loci_genes <- loci_genes %>% filter(eqtl_id %in% all_info$id)

fwrite(loci, file.path(RES, "t2d_top_loci.csv"))
fwrite(loci_genes, file.path(RES, "t2d_loci_genes.csv"))
cat("Loci:", nrow(loci), "| candidate genes with eQTL data:",
    n_distinct(loci_genes$ensembl_gene_id), "\n")
print(loci_genes %>% group_by(lead_snp) %>%
        summarise(genes = paste(external_gene_name, collapse = ", ")), n = Inf)
