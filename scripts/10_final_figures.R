# Publication versions of the two main figures (replaces fig1-fig3 from 09).
#   fig_A_coloc_ld:      why only KIF11 colocalized (LD between top eQTL and top T2D variants)
#   fig_B_metabolites:   metabolite -> T2D and T2D -> metabolite side by side, same row order
source("00_config.R")
suppressPackageStartupMessages(library(ggplot2))
lib <- file.path(Sys.getenv("HOME"), "R", "library")
if (!requireNamespace("patchwork", quietly = TRUE))
  install.packages("patchwork", lib = lib, repos = "https://cloud.r-project.org")
library(patchwork)
fig_dir <- file.path(RES, "figures"); dir.create(fig_dir, showWarnings = FALSE)

# ---------- Figure A: LD between top variants, grouped by locus ----------
diag       <- fread(file.path(RES, "day1_coloc_diagnostics.csv"))
loci_genes <- fread(file.path(RES, "t2d_loci_genes.csv"))
locus_name <- c(rs7903146 = "TCF7L2", rs1111875 = "HHEX/IDE", rs780094 = "GCKR",
                rs1552224 = "ARAP1", rs7756992 = "CDKAL1", rs10811661 = "CDKN2A/B",
                rs1801214 = "WFS1", rs516946 = "ANK1", rs6767484 = "IGF2BP2",
                rs9928094 = "FTO", rs1899951 = "PPARG", rs7607777 = "THADA",
                rs11708067 = "ADCY5", rs13389219 = "GRB14", rs1359790 = "SPRY2",
                rs2796441 = "TLE1")

d <- diag %>%
  left_join(distinct(loci_genes, eqtl_id, lead_snp), by = "eqtl_id") %>%
  filter(!is.na(ld_r2)) %>%
  mutate(locus = ifelse(lead_snp %in% names(locus_name),
                        paste0(locus_name[lead_snp], "\n", lead_snp), lead_snp),
         coloc = factor(ifelse(PP.H4 > COLOC_H4, "Shared causal variant (PP.H4 > 0.8)",
                               "Distinct causal variants"),
                        levels = c("Shared causal variant (PP.H4 > 0.8)", "Distinct causal variants")))
n_dropped <- nrow(diag) - nrow(d)

pA <- ggplot(d, aes(ld_r2, reorder(gene, ld_r2), colour = coloc)) +
  geom_vline(xintercept = 0.8, linetype = 2, colour = "grey40") +
  geom_point(size = 2.6) +
  facet_grid(locus ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_colour_manual(values = c("#1b7837", "grey60"), drop = FALSE) +
  labs(x = bquote("LD" ~ r^2 ~ "between top eQTL variant and top T2D variant"),
       y = NULL, colour = NULL,
       title = "Only KIF11 shares a causal variant with T2D",
       subtitle = "Genes whose blood expression was associated with T2D by MR (FDR < 0.05), by T2D locus",
       caption = paste0("Dashed line: r\u00b2 = 0.8. ", n_dropped,
                        " gene (ARAP1) omitted: its top eQTL variant is absent from the 1000 Genomes reference.")) +
  theme_minimal(base_size = 11) +
  theme(strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 8.5),
        panel.spacing.y = unit(2, "pt"),
        panel.grid.major.y = element_blank(),
        legend.position = "top", legend.justification = "left",
        plot.title.position = "plot", plot.caption = element_text(hjust = 0, colour = "grey30"))
hA <- 0.24 * nrow(d) + 2.2
ggsave(file.path(fig_dir, "fig_A_coloc_ld.png"), pA, width = 8, height = hA, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "fig_A_coloc_ld.pdf"), pA, width = 8, height = hA)

# ---------- Figure B: bidirectional metabolite MR ----------
fwd <- fread(file.path(RES, "day2_metabolite_to_t2d.csv"))
rev <- fread(file.path(RES, "day2_t2d_to_metabolite.csv"))
ord <- rev %>% arrange(b) %>% pull(metabolite)
sig_levels <- c("FDR < 0.05", "Not significant")
prep <- function(x) x %>% mutate(metabolite = factor(metabolite, levels = ord),
                                 sig = factor(ifelse(fdr < FDR_CUTOFF, sig_levels[1], sig_levels[2]),
                                              levels = sig_levels))
col_scale <- scale_colour_manual(values = c("FDR < 0.05" = "#08306b", "Not significant" = "grey60"),
                                 drop = FALSE, name = NULL)
base_theme <- theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), plot.title.position = "plot")

pB1 <- ggplot(prep(fwd), aes(or, metabolite, colour = sig)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = or_lci95, xmax = or_uci95), size = 0.35) +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 4, 6)) + col_scale +
  labs(title = "A. Effect of metabolite on T2D",
       x = "Odds ratio for T2D per SD higher metabolite", y = NULL) + base_theme

pB2 <- ggplot(prep(rev), aes(b, metabolite, colour = sig)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
  geom_pointrange(aes(xmin = lci95, xmax = uci95), size = 0.35) + col_scale +
  labs(title = "B. Effect of T2D liability on metabolite",
       x = "SD change per unit log-odds of T2D liability", y = NULL) +
  base_theme + theme(axis.text.y = element_blank())

pB <- (pB1 + pB2) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "T2D liability changes many metabolites; few metabolites change T2D risk",
                  caption = "Two-sample MR, inverse-variance weighted estimates with 95% CIs. Rows ordered by the effect in panel B.",
                  theme = theme(plot.title = element_text(size = 13),
                                plot.caption = element_text(hjust = 0, colour = "grey30"))) &
  theme(legend.position = "bottom")
ggsave(file.path(fig_dir, "fig_B_metabolites.png"), pB, width = 10, height = 6.5, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "fig_B_metabolites.pdf"), pB, width = 10, height = 6.5)

cat("Saved fig_A_coloc_ld and fig_B_metabolites (.png and .pdf) in", fig_dir, "\n")
