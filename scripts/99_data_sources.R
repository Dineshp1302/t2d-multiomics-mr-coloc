# Builds a citation table for every OpenGWAS dataset the pipeline has used,
# straight from OpenGWAS metadata (author, year, PubMed ID, sample size).
# Re-run at the end of each day; Day 2 scripts add their IDs to extra_dataset_ids.txt.
source("00_config.R")

ids <- c("ieu-b-40", T2D_ID)
f <- file.path(RES, "t2d_loci_genes.csv")
if (file.exists(f)) ids <- c(ids, unique(fread(f)$eqtl_id))
extra <- file.path(RES, "extra_dataset_ids.txt")
if (file.exists(extra)) ids <- c(ids, readLines(extra))
ids <- unique(ids)

info <- as.data.frame(gwasinfo(ids))
for (col in c("trait", "author", "year", "pmid", "consortium", "sample_size",
              "ncase", "ncontrol", "population"))
  if (!col %in% names(info)) info[[col]] <- NA

fwrite(info[, c("id", "trait", "author", "year", "pmid", "consortium", "sample_size",
                "ncase", "ncontrol", "population")],
       file.path(RES, "data_sources_all_datasets.csv"))

# One row per source study (all eqtl-a-* datasets come from eQTLGen)
summary_tab <- info %>%
  mutate(source = case_when(startsWith(id, "eqtl-a-") ~ "eQTLGen cis-eQTLs (eqtl-a-*)",
                            startsWith(id, "prot-")   ~ paste0("pQTL (", sub("-[^-]*$", "", id), "-*)"),
                            startsWith(id, "met-")    ~ paste0("Metabolite QTL (", sub("-[^-]*$", "", id), "-*)"),
                            TRUE ~ id)) %>%
  group_by(source) %>%
  summarise(n_datasets = n(),
            example_trait = first(trait),
            author = first(author), year = first(year), pmid = first(pmid),
            consortium = first(consortium),
            max_sample_size = suppressWarnings(max(as.numeric(sample_size), na.rm = TRUE)),
            population = first(population), .groups = "drop")

fwrite(summary_tab, file.path(RES, "data_sources_summary.csv"))
print(summary_tab, width = Inf)
cat("\nSaved data_sources_summary.csv and data_sources_all_datasets.csv in", RES, "\n")
