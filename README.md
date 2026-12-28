# From genetic variant to disease mechanism in type 2 diabetes

Two-sample Mendelian randomization (MR) and colocalization tracing type 2 diabetes (T2D) risk from GWAS loci to blood gene expression, plasma proteins and circulating metabolites. All data are public GWAS and QTL summary statistics accessed through the [MRC IEU OpenGWAS](https://opengwas.io) API.

## Summary

Most genetic risk variants for type 2 diabetes (T2D) lie outside genes, so it is often unclear which genes, proteins or metabolites carry their effects. This project traces T2D risk from the 20 strongest GWAS loci through three molecular layers (blood gene expression, plasma proteins and circulating metabolites) using two-sample Mendelian randomization (MR) and colocalization on public summary statistics from the MRC IEU OpenGWAS database.

Blood expression of 31 genes was associated with T2D by MR, but only *KIF11* at the *HHEX/IDE* locus shared a causal variant with T2D; the rest reflected linkage disequilibrium rather than shared biology. Protein data were too limited to link any plasma protein to T2D. In the metabolite analysis, genetic liability to T2D raised glucose, alanine and the branched-chain amino acids and lowered HDL cholesterol and glycine, while the branched-chain amino acids showed no evidence of causing T2D. Together, the results suggest that most T2D risk variants act through tissues other than blood, such as pancreatic islets, and that raised branched-chain amino acids are mainly a consequence of T2D liability rather than a cause.

## Key findings

- **Gene expression.** Blood expression of 31 of 91 testable genes at the 20 strongest T2D loci was associated with T2D by MR (FDR < 0.05), but only *KIF11* (*HHEX/IDE* locus) colocalized with the T2D signal (PP.H4 = 0.88). For the others, the top eQTL and T2D variants were in weak LD, so their MR signals reflected LD rather than shared causal variants.
- **Plasma proteins.** Only 2 of 21 matched proteins had usable cis-pQTL instruments in INTERVAL (N = 3,301); neither was associated with T2D.
- **Metabolites.** Genetic liability to T2D raised glucose, alanine and the branched-chain amino acids (BCAAs) and lowered glycine, HDL and LDL cholesterol. The BCAAs showed no evidence of causing T2D, consistent with raised BCAAs being mainly a consequence of T2D liability.
- **Positive control.** Genetically higher BMI increased T2D risk (OR 2.72 per SD, 95% CI 2.39–3.08), consistent across four MR methods.

| Figure | Shows |
| --- | --- |
| ![Figure A](results/figures/fig_A_coloc_ld.png) | LD between each gene's top eQTL variant and the top T2D variant, by locus |
| ![Figure B](results/figures/fig_B_metabolites.png) | Metabolite → T2D and T2D → metabolite MR, side by side |

## Workflow

```mermaid
flowchart LR
    T2D["T2D GWAS<br/>Xue et al. 2018"] --> LOCI["20 lead loci<br/>03"]
    BMI["BMI GWAS<br/>Yengo et al. 2018"] --> PC["Positive control<br/>BMI to T2D MR<br/>02"]
    LOCI --> GENES["120 nearby genes<br/>Ensembl GRCh37"]
    GENES --> EMR["Expression MR<br/>eQTLGen<br/>04"]
    EMR --> COLOC["Colocalization<br/>and LD checks<br/>05, 06"]
    GENES --> PMR["Protein MR<br/>and coloc<br/>INTERVAL<br/>07"]
    MET["19 metabolites<br/>UK Biobank NMR"] --> BMR["Bidirectional<br/>metabolite MR<br/>08"]
    T2D --> BMR
    COLOC --> OUT["Evidence summary<br/>and figures<br/>09, 10"]
    PMR --> OUT
    BMR --> OUT
    OUT --> CITE["Data source table<br/>99"]
```

Numbers in the boxes are script prefixes in `scripts/`.

## Repository structure

```
qtl_mr/
├── README.md
├── scripts/
│   ├── 00_config.R              shared paths, dataset IDs, thresholds, caching helper
│   ├── 00_helpers.R             coloc, MR and citation-logging helpers (Day 2)
│   ├── 00_setup_dirs.sh         creates the project folders
│   ├── 01_install_packages.R    installs R packages
│   ├── 02_test_mr_bmi_t2d.R     positive control: BMI -> T2D
│   ├── 03_t2d_loci_to_genes.R   lead T2D loci -> nearby protein-coding genes
│   ├── 04_eqtl_mr.R             blood expression -> T2D MR
│   ├── 05_coloc_eqtl.R          colocalization of eQTL and T2D signals
│   ├── 06_coloc_diagnostics.R   LD between top eQTL and top T2D variants
│   ├── 07_protein_mr_coloc.R    plasma protein -> T2D MR and coloc
│   ├── 08_metabolite_mr.R       metabolite <-> T2D bidirectional MR
│   ├── 09_summary_figures.R     evidence table, draft figures, sessionInfo
│   ├── 10_final_figures.R       final figures A and B
│   ├── 99_data_sources.R        citation table from OpenGWAS metadata
│   └── run_r.sbatch             optional SLURM runner
└── results/
    ├── *.csv                    result tables (MR, coloc, metabolites, data sources)
    ├── sessionInfo.txt          R and package versions
    └── figures/                 PNG and PDF figures
```

## How to run

**Requirements:** R ≥ 4.3 (developed on R 4.5.2) and an internet connection. Packages: TwoSampleMR, ieugwasr, coloc, susieR, data.table, dplyr, tidyr, ggplot2, patchwork, jsonlite.

1. **Get an OpenGWAS token.** Sign in at [api.opengwas.io](https://api.opengwas.io), generate a token and add `OPENGWAS_JWT=<your token>` to `~/.Renviron`. Never commit this file.
2. **Set the project path.** Edit `PROJ` in `scripts/00_config.R` to where you cloned the repository.
3. **Run the scripts in order** from the `scripts/` folder:

```r
setwd("scripts")
source("01_install_packages.R")
source("02_test_mr_bmi_t2d.R")
source("03_t2d_loci_to_genes.R")
source("04_eqtl_mr.R")
source("05_coloc_eqtl.R")
source("06_coloc_diagnostics.R")
source("07_protein_mr_coloc.R")
source("08_metabolite_mr.R")
source("09_summary_figures.R")
source("10_final_figures.R")
source("99_data_sources.R")
```

Every API response is cached as an `.rds` file under `results/`, so an interrupted script resumes where it stopped. The caches are excluded from the repository and are rebuilt on the first run (about an hour in total, depending on OpenGWAS rate limits).

## Main outputs

| File | Contents |
| --- | --- |
| `results/mr_eqtl_t2d.csv` | Expression MR for all tested genes |
| `results/day1_genes_mr_coloc.csv` | MR-significant genes with coloc posteriors |
| `results/day1_coloc_diagnostics.csv` | Top eQTL and T2D variants, their LD, interpretation |
| `results/day2_protein_mr_coloc.csv` | Protein MR and coloc |
| `results/day2_metabolite_to_t2d.csv` | Metabolite → T2D MR with sensitivity analyses |
| `results/day2_t2d_to_metabolite.csv` | T2D → metabolite MR |
| `results/day2_metabolite_direction.csv` | Direction of evidence per metabolite |
| `results/day2_gene_evidence_summary.csv` | Evidence per gene across layers |
| `results/data_sources_all_datasets.csv` | Every OpenGWAS dataset ID used (supplementary table) |

## Data sources

All summary statistics are European-ancestry and were accessed through the OpenGWAS API on 27–28 December 2026. Cite the original studies, not only OpenGWAS.

| Data | OpenGWAS ID | Sample size | Reference |
| --- | --- | --- | --- |
| T2D GWAS | ebi-a-GCST006867 | 61,714 cases, 596,424 controls | Xue A, Wu Y, Zhu Z, et al. Genome-wide association analyses identify 143 risk variants and putative regulatory mechanisms for type 2 diabetes. *Nat Commun.* 2018;9:2941. PMID 30054458 |
| BMI GWAS (positive control) | ieu-b-40 | 681,275 | Yengo L, Sidorenko J, Kemper KE, et al. Meta-analysis of genome-wide association studies for height and body mass index in ~700000 individuals of European ancestry. *Hum Mol Genet.* 2018;27(20):3641–3649. PMID 30124842 |
| Blood cis-eQTLs | eqtl-a-* | up to 31,684 | Võsa U, Claringbould A, Westra HJ, et al. Large-scale cis- and trans-eQTL analyses identify thousands of genetic loci and polygenic scores that regulate blood gene expression. *Nat Genet.* 2021;53:1300–1310. |
| Plasma pQTLs | prot-a-* | 3,301 | Sun BB, Maranville JC, Peters JE, et al. Genomic atlas of the human plasma proteome. *Nature.* 2018;558:73–79. PMID 29875488 |
| Plasma pQTLs (searched only) | prot-c-* | not recorded in OpenGWAS | Suhre K, Arnold M, Bhagwat AM, et al. Connecting genetic risk to disease end points through the human blood plasma proteome. *Nat Commun.* 2017;8:14357. PMID 28240269 |
| Metabolites (UK Biobank NMR) | met-d-* | up to 115,078 | Borges MC, Haycock PC, Zheng J, et al. Role of circulating polyunsaturated fatty acids on cardiovascular diseases risk: analysis using Mendelian randomization and fatty acid genetic association data from over 114,000 UK Biobank participants. *BMC Med.* 2022;20:210. PMID 35692035 |
| LD reference (clumping, LD checks) | — | — | 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature.* 2015;526:68–74. |
| Gene coordinates | — | — | Yates A, Beal K, Keenan S, et al. The Ensembl REST API: Ensembl data for any language. *Bioinformatics.* 2015;31(1):143–145. |
| Gene-to-protein names | — | — | The UniProt Consortium. UniProt: the Universal Protein Knowledgebase. *Nucleic Acids Res* (cite the current database-issue paper). |

### Data infrastructure

- Elsworth B, Lyon M, Alexander T, et al. The MRC IEU OpenGWAS data infrastructure. *bioRxiv.* 2020. doi:10.1101/2020.08.10.244293
- Lyon MS, Andrews SJ, Elsworth B, et al. The variant call format provides efficient and robust storage of GWAS summary statistics. *Genome Biol.* 2021;22:32.
- Hemani G, Zheng J, Elsworth B, et al. The MR-Base platform supports systematic causal inference across the human phenome. *eLife.* 2018;7:e34408.

### Methods

- Burgess S, Butterworth A, Thompson SG. Mendelian randomization analysis with multiple genetic variants using summarized data. *Genet Epidemiol.* 2013;37(7):658–665.
- Bowden J, Davey Smith G, Burgess S. Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. *Int J Epidemiol.* 2015;44(2):512–525.
- Bowden J, Davey Smith G, Haycock PC, Burgess S. Consistent estimation in Mendelian randomization with some invalid instruments using a weighted median estimator. *Genet Epidemiol.* 2016;40(4):304–314.
- Hartwig FP, Davey Smith G, Bowden J. Robust inference in summary data Mendelian randomization via the zero modal pleiotropy assumption. *Int J Epidemiol.* 2017;46(6):1985–1998.
- Giambartolomei C, Vukcevic D, Schadt EE, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genet.* 2014;10(5):e1004383.
- Skrivankova VW, Richmond RC, Woolf BAR, et al. Strengthening the reporting of observational studies in epidemiology using Mendelian randomization: the STROBE-MR statement. *JAMA.* 2021;326(16):1614–1621.

## Limitations

Blood eQTLs and plasma proteins are proxies for the tissues where many T2D variants act (pancreatic islets, liver, adipose, muscle). The protein data are small (N = 3,301), most gene and protein estimates rest on one instrument, UK Biobank contributes to both the T2D GWAS and the metabolite data (sample overlap), and all data are from European-ancestry populations.

## Acknowledgements

We thank the investigators of the GIANT consortium, Xue et al., the eQTLGen consortium, the INTERVAL and KORA studies, UK Biobank and Nightingale Health, and the MRC IEU OpenGWAS project for making summary statistics publicly available. Analyses were run on the Northeastern University Research Computing Explorer cluster.

## Use of AI tools

This project was developed with assistance from Claude (Anthropic; model Claude Opus 5.5), accessed through claude.ai in December 2026. Claude was used to help plan the writing and debugging the R scripts, troubleshoot the computing environment and draft documentation. All analyses were run by the author on the Northeastern University Explorer cluster, and the author reviewed the code, checked the results and verified the references.
