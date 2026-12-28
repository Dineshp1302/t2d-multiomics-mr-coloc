
# Day 2 morning: plasma proteins encoded by genes at all 20 T2D loci -> T2D.
# pQTLs come from OpenGWAS prot-* datasets (mainly prot-a: INTERVAL, Sun et al. 2018,
# SomaLogic, N = 3,301). OpenGWAS names these by protein, so gene symbols are matched
# to protein names through UniProt.
source("00_config.R"); source("00_helpers.R")

loci_genes <- fread(file.path(RES, "t2d_loci_genes.csv"))
symbols <- unique(na.omit(loci_genes$external_gene_name))

# 1. Protein names for our genes from UniProt (reviewed human entries)
uniprot_lookup <- function(syms) {
  chunks <- split(syms, ceiling(seq_along(syms) / 40))
  bind_rows(lapply(chunks, function(s) {
    q <- paste0("(", paste0("gene_exact:", s, collapse = " OR "),
                ") AND organism_id:9606 AND reviewed:true")
    url <- paste0("https://rest.uniprot.org/uniprotkb/search?format=tsv&size=500",
                  "&fields=accession,gene_primary,gene_synonym,protein_name&query=",
                  URLencode(q, reserved = TRUE))
    d <- read.delim(url, sep = "\t", quote = "", check.names = FALSE,
                    stringsAsFactors = FALSE, colClasses = "character")
    names(d) <- c("accession", "gene_primary", "gene_synonym", "protein_names")
    Sys.sleep(0.5)
    d
  }))
}
up <- cached(file.path(RES, "uniprot_names.rds"), uniprot_lookup(symbols))

all_names <- function(x) {
  x <- gsub("\\[.*?\\]", "", x)
  rec <- trimws(sub(" \\(.*$", "", x))
  alt <- regmatches(x, gregexpr("\\(([^()]*)\\)", x))[[1]]
  alt <- trimws(gsub("^\\(|\\)$", "", alt))
  unique(c(rec, alt[!grepl("^EC ", alt)]))
}
name_map <- bind_rows(lapply(seq_len(nrow(up)), function(i) {
  syms_row <- c(up$gene_primary[i], strsplit(up$gene_synonym[i], " ")[[1]])
  ours <- intersect(syms_row, symbols)
  if (!length(ours)) return(NULL)
  expand.grid(gene = ours, protein_name = all_names(up$protein_names[i]),
              stringsAsFactors = FALSE)
}))

# 2. Match protein names to OpenGWAS pQTL datasets
all_info <- cached(file.path(RES, "opengwas_gwasinfo.rds"), gwasinfo())
prot_info <- all_info %>% filter(grepl("^prot-", id)) %>%
  transmute(prot_id = id, trait, sample_size, key = tolower(trimws(trait)))
gene_prot <- name_map %>% mutate(key = tolower(trimws(protein_name))) %>%
  inner_join(prot_info, by = "key") %>%
  distinct(gene, prot_id, trait, sample_size)
fwrite(gene_prot, file.path(RES, "gene_protein_datasets.csv"))
cat("Genes with a plasma pQTL dataset:", n_distinct(gene_prot$gene),
    "| pQTL datasets:", nrow(gene_prot), "\n")
print(as.data.frame(gene_prot))
if (!nrow(gene_prot)) stop("No pQTL datasets matched: send this output to check the name matching.")
log_dataset_ids(gene_prot$prot_id)

# 3. cis-pQTL instruments (within 1 Mb of the gene), F > 10
gene_pos <- loci_genes %>% distinct(gene = external_gene_name, chr, start_position, end_position)
chunk_dir <- file.path(RES, "pqtl_instrument_chunks"); dir.create(chunk_dir, showWarnings = FALSE)
ids <- unique(gene_prot$prot_id)
chunks <- split(ids, ceiling(seq_along(ids) / 20))
exp <- rbindlist(lapply(seq_along(chunks), function(i) {
  cached(file.path(chunk_dir, sprintf("chunk_%03d.rds", i)), {
    cat("Fetching pQTL instruments, chunk", i, "of", length(chunks), "\n")
    extract_instruments(chunks[[i]], p1 = 5e-8, clump = TRUE, r2 = 0.001, kb = 10000)
  })
}), fill = TRUE)
if (!nrow(exp)) stop("No proteins had genome-wide significant pQTLs.")

exp <- exp %>%
  inner_join(gene_prot %>% select(gene, prot_id), by = c("id.exposure" = "prot_id"),
             relationship = "many-to-many") %>%
  inner_join(gene_pos, by = "gene") %>%
  filter(as.character(chr.exposure) == as.character(chr),
         pos.exposure >= start_position - 1e6, pos.exposure <= end_position + 1e6,
         (beta.exposure / se.exposure)^2 > 10) %>%
  distinct(id.exposure, SNP, .keep_all = TRUE)
saveRDS(exp, file.path(RES, "pqtl_cis_instruments.rds"))
cat("Proteins with valid cis-pQTL instruments:", n_distinct(exp$id.exposure), "\n")
if (!nrow(exp)) stop("No proteins had cis-pQTL instruments; Day 2 continues with 08 (metabolites).")

# 4. MR on T2D
out <- cached(file.path(RES, "t2d_outcome_for_pqtl.rds"),
              extract_outcome_data(unique(exp$SNP), T2D_ID, proxies = TRUE))
dat <- harmonise_data(exp, out)
res <- mr_wald_or_ivw(dat) %>% generate_odds_ratios() %>%
  left_join(distinct(exp, id.exposure, gene), by = "id.exposure") %>%
  left_join(distinct(gene_prot, prot_id, trait), by = c("id.exposure" = "prot_id")) %>%
  select(gene, protein = trait, prot_id = id.exposure, method, nsnp,
         b, se, or, or_lci95, or_uci95, pval, fdr) %>%
  arrange(pval)

# 5. Coloc for nominally significant proteins (few proteins, so use p < 0.05 to screen)
s_case <- t2d_case_fraction()
to_coloc <- res %>% filter(pval < 0.05)
col <- rbindlist(lapply(seq_len(nrow(to_coloc)), function(i) {
  g <- gene_pos[gene_pos$gene == to_coloc$gene[i], ][1, ]
  n_fb <- gene_prot$sample_size[gene_prot$prot_id == to_coloc$prot_id[i]][1]
  tryCatch(coloc_with_t2d(to_coloc$prot_id[i], g$chr, g$start_position, g$end_position,
                          file.path(RES, "coloc_regions_pqtl"), s_case, n_fallback = n_fb),
           error = function(err) { message(to_coloc$prot_id[i], ": ", conditionMessage(err)); NULL })
}))
# No protein reached p < 0.05: keep an empty table with the right columns so the join works
if (!nrow(col)) col <- data.table(exposure_id = character(), nsnps = numeric(),
                                  PP.H3 = numeric(), PP.H4 = numeric())

final <- res %>%
  left_join(col, by = c("prot_id" = "exposure_id")) %>%
  mutate(supported = fdr < FDR_CUTOFF & !is.na(PP.H4) & PP.H4 > COLOC_H4)
fwrite(final, file.path(RES, "day2_protein_mr_coloc.csv"))

cat("\nProteins tested:", nrow(final), "| FDR <", FDR_CUTOFF, ":", sum(final$fdr < FDR_CUTOFF),
    "| MR + coloc support:", sum(final$supported), "\n")
print(as.data.frame(final %>% select(gene, protein, nsnp, or, pval, fdr, PP.H3, PP.H4, supported)))
