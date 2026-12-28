# Day 2 afternoon: evidence summary across layers + figures.
source("00_config.R")
suppressPackageStartupMessages(library(ggplot2))
fig_dir <- file.path(RES, "figures"); dir.create(fig_dir, showWarnings = FALSE)
rd <- function(f) { p <- file.path(RES, f); if (file.exists(p)) fread(p) else NULL }

loci_genes <- rd("t2d_loci_genes.csv")
eqtl_mr    <- rd("mr_eqtl_t2d.csv")
eqtl_col   <- rd("day1_genes_mr_coloc.csv")
prot       <- rd("day2_protein_mr_coloc.csv")

# 1. Gene-by-layer evidence table
ev <- loci_genes %>% distinct(lead_snp, gene = external_gene_name) %>%
  left_join(eqtl_mr %>% group_by(gene) %>% summarise(eqtl_fdr = min(fdr)), by = "gene") %>%
  left_join(eqtl_col %>% group_by(gene) %>% summarise(eqtl_H4 = max(PP.H4, na.rm = TRUE)), by = "gene")
if (!is.null(prot) && nrow(prot)) {
  ev <- ev %>% left_join(prot %>% group_by(gene) %>%
                           summarise(pqtl_fdr = min(fdr), pqtl_H4 = suppressWarnings(max(PP.H4, na.rm = TRUE))),
                         by = "gene")
} else ev <- ev %>% mutate(pqtl_fdr = NA_real_, pqtl_H4 = NA_real_)

ev <- ev %>% mutate(
  `Expression MR`    = case_when(is.na(eqtl_fdr) ~ "not tested", eqtl_fdr < FDR_CUTOFF ~ "yes", TRUE ~ "no"),
  `Expression coloc` = case_when(is.na(eqtl_H4) | !is.finite(eqtl_H4) ~ "not tested", eqtl_H4 > COLOC_H4 ~ "yes", TRUE ~ "no"),
  `Protein MR`       = case_when(is.na(pqtl_fdr) ~ "not tested", pqtl_fdr < FDR_CUTOFF ~ "yes", TRUE ~ "no"),
  `Protein coloc`    = case_when(is.na(pqtl_H4) | !is.finite(pqtl_H4) ~ "not tested", pqtl_H4 > COLOC_H4 ~ "yes", TRUE ~ "no"))
fwrite(ev, file.path(RES, "day2_gene_evidence_summary.csv"))

plot_ev <- ev %>%
  filter(`Expression MR` == "yes" | `Protein MR` == "yes") %>%
  tidyr::pivot_longer(c(`Expression MR`, `Expression coloc`, `Protein MR`, `Protein coloc`),
                      names_to = "layer", values_to = "evidence") %>%
  mutate(layer = factor(layer, levels = c("Expression MR", "Expression coloc", "Protein MR", "Protein coloc")),
         label = paste0(gene, " (", lead_snp, ")"))
p1 <- ggplot(plot_ev, aes(layer, label, fill = evidence)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  scale_fill_manual(values = c(yes = "#1b7837", no = "#d9d9d9", `not tested` = "#ffffff")) +
  labs(x = NULL, y = NULL, fill = NULL,
       title = "Evidence linking genes at T2D loci to disease",
       subtitle = "Genes with MR support in at least one layer; coloc threshold PP.H4 > 0.8") +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(fig_dir, "fig1_gene_evidence.png"), p1, width = 7.5, height = 0.28 * n_distinct(plot_ev$label) + 2, dpi = 300)
ggsave(file.path(fig_dir, "fig1_gene_evidence.pdf"), p1, width = 7.5, height = 0.28 * n_distinct(plot_ev$label) + 2)

# 2. Metabolite forest plots (forward and reverse)
fwd <- rd("day2_metabolite_to_t2d.csv"); rev <- rd("day2_t2d_to_metabolite.csv")
if (!is.null(fwd)) {
  p2 <- ggplot(fwd, aes(or, reorder(metabolite, or), colour = fdr < FDR_CUTOFF)) +
    geom_vline(xintercept = 1, linetype = 2) +
    geom_pointrange(aes(xmin = or_lci95, xmax = or_uci95)) +
    scale_colour_manual(values = c(`TRUE` = "#b2182b", `FALSE` = "grey50"), name = "FDR < 0.05") +
    scale_x_log10() + labs(x = "Odds ratio for T2D per SD higher metabolite (IVW)", y = NULL,
                           title = "Metabolites -> type 2 diabetes") + theme_minimal(base_size = 11)
  ggsave(file.path(fig_dir, "fig2_metabolite_to_t2d.png"), p2, width = 7.5, height = 0.3 * nrow(fwd) + 2, dpi = 300)
  ggsave(file.path(fig_dir, "fig2_metabolite_to_t2d.pdf"), p2, width = 7.5, height = 0.3 * nrow(fwd) + 2)
}
if (!is.null(rev)) {
  p3 <- ggplot(rev, aes(b, reorder(metabolite, b), colour = fdr < FDR_CUTOFF)) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_pointrange(aes(xmin = lci95, xmax = uci95)) +
    scale_colour_manual(values = c(`TRUE` = "#2166ac", `FALSE` = "grey50"), name = "FDR < 0.05") +
    labs(x = "SD change in metabolite per unit log-odds of T2D liability (IVW)", y = NULL,
         title = "Type 2 diabetes -> metabolites (reverse MR)") + theme_minimal(base_size = 11)
  ggsave(file.path(fig_dir, "fig3_t2d_to_metabolite.png"), p3, width = 7.5, height = 0.3 * nrow(rev) + 2, dpi = 300)
  ggsave(file.path(fig_dir, "fig3_t2d_to_metabolite.pdf"), p3, width = 7.5, height = 0.3 * nrow(rev) + 2)
}

# 3. Direction summary for metabolites: cause, consequence, both or neither
if (!is.null(fwd) && !is.null(rev)) {
  dir_tab <- full_join(fwd %>% select(metabolite, fwd_or = or, fwd_fdr = fdr),
                       rev %>% select(metabolite, rev_b = b, rev_fdr = fdr), by = "metabolite") %>%
    mutate(direction = case_when(fwd_fdr < FDR_CUTOFF & rev_fdr < FDR_CUTOFF ~ "bidirectional",
                                 fwd_fdr < FDR_CUTOFF ~ "metabolite -> T2D",
                                 rev_fdr < FDR_CUTOFF ~ "T2D -> metabolite",
                                 TRUE ~ "no evidence")) %>% arrange(direction, fwd_fdr)
  fwrite(dir_tab, file.path(RES, "day2_metabolite_direction.csv"))
  cat("\nMetabolite direction summary:\n"); print(as.data.frame(dir_tab))
}

cat("\nGenes with any MR support:\n")
print(as.data.frame(ev %>% filter(`Expression MR` == "yes" | `Protein MR` == "yes") %>%
                      select(gene, lead_snp, `Expression MR`, `Expression coloc`, `Protein MR`, `Protein coloc`)))
cat("\nFigures saved in", fig_dir, "\n")
sessionInfo_file <- file.path(RES, "sessionInfo.txt")
writeLines(capture.output(sessionInfo()), sessionInfo_file)
cat("R and package versions saved to", sessionInfo_file, "\n")
