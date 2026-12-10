# ---------------------------
# Script Name: 2.molecular_feature_extraction.R
# Purpose:
#   Construct hepatic gene-expression proxies and molecular
#   signature scores linked to individual phenotypes.
#
# Workflow:
#   1. Load and validate integrated RNA data.
#   2. Aggregate transcripts by gene symbol.
#   3. Define candidate panels and the mouse SenMayo gene set.
#   4. Standardize expression and assess panel coverage.
#   5. Score signatures and integrate individual candidate genes.
#   6. Define analysis populations and export features.
#
# Author: Jakob Lindh
# Date Created: 2026-11-25
# Email: jakob.lindh@outlook.com
# ---------------------------

# Load required packages
library(tidyverse)

# ---------------------------
# Functions
# ---------------------------

# Calculate an equal-weight mean gene z-score.
# Require at least 70% panel coverage and two usable genes.
# SenMayo is scored here by mean z-score, not original GSEA.
score_panel <- function(genes) {
  used <- intersect(unique(genes), rownames(Gene_z))
  
  if (length(used) < max(2, ceiling(0.7 * length(unique(genes))))) {
    return(rep(NA_real_, ncol(Gene_z)))
  }
  
  colMeans(Gene_z[used, , drop = FALSE])
}


# ---------------------------
# Environment Setup
# ---------------------------
main_folder <- "C:/Users/Jakob/Desktop/Eval"
output_dir <- file.path(main_folder, "Output")


# ---------------------------
# Load datasets
# ---------------------------
BXD <- readRDS(file.path(output_dir, "BXD_integrated.rds"))
df <- BXD$metadata
RNA_annotation <- BXD$annotation
RNA_matrix <- BXD$expression


# ---------------------------
# RNA Matrix Validation
# ---------------------------
stopifnot(
  identical(colnames(RNA_matrix), as.character(df$RNA_ID)),
  identical(rownames(RNA_matrix), as.character(RNA_annotation$Accession)),
  !anyDuplicated(df$RNA_ID),
  all(is.finite(RNA_matrix))
)


# ---------------------------
# Transcript-to-Gene Aggregation
# ---------------------------

# Ensembl_ID in this source is a transcript ID.
# Group by gene symbol instead.
# Mean log2 expression is a gene-level proxy, not gene FPKM.
symbol <- trimws(RNA_annotation$Gene_Symbol)
keep <- !is.na(symbol) & nzchar(symbol) & symbol != "NA"
counts <- table(symbol[keep])
# Sum transcript values by gene symbol
Gene_matrix <- rowsum(
  RNA_matrix[keep, , drop = FALSE],
  symbol[keep],
  reorder = TRUE
)
# Divide by transcript count to obtain mean log2 expression
Gene_matrix <- sweep(
  Gene_matrix,
  1,
  as.numeric(counts[rownames(Gene_matrix)]),
  "/"
)

stopifnot(identical(colnames(Gene_matrix), as.character(df$RNA_ID)))


# ---------------------------
# Candidate Gene Panels
# ---------------------------

# Candidate panels: hypothesis-driven, not validated pathway activity measures.
gene_panels <- list(
  Ketogenesis = c("Hmgcs2", "Hmgcl", "Bdh1"),
  Fatty_Acid_Oxidation = c("Cpt1a", "Ppara", "Acadm", "Acox1"),
  Lipogenesis = c("Fasn", "Acaca", "Scd1", "Srebf1"),
  Lipoprotein_Secretion = c("Apob", "Mttp"),
  Lipoprotein_Clearance = c("Ldlr", "Pcsk9", "Apoe"),
  SASP = c(
    "Il6", "Il1a", "Il1b", "Tnf", "Ccl2",
    "Ccl5", "Cxcl1", "Cxcl2", "Cxcl10", "Mmp3",
    "Mmp9", "Mmp12", "Serpine1", "Igfbp7", "Gdf15"
  ),
  Fibrosis = c("Col1a1", "Acta2", "Tgfb1"),
  Macrophage_markers = c("Adgre1", "Cd68", "Csf1r", "Itgam")
)

# Keep individual markers separate (Lmnb1 has opposite expected direction).
individual_markers <- c(
  "Cdkn2a", "Cdkn1a", "Cdkn2b", "Glb1", "Lmnb1",
  "Cd38"
)

# ---------------------------
# SenMayo Gene Set
# ---------------------------

# MSigDB mouse SAUL_SEN_MAYO (MM16098), mapped mouse symbols,
# deduplicated; source: https://gsea-msigdb.org/gsea/msigdb/mouse/geneset/SAUL_SEN_MAYO.html
# Source publication: Saul et al. 2022, doi:10.1038/s41467-022-32552-1.
# MSigDB gene set CC BY 4.0; mapped membership transcribed 2026-11-25.
senmayo <- c(
  "Acvr1b", "Ang", "Angpt1", "Angptl4", "Areg", "Axl", "Bex3",
  "Bmp2", "Bmp6", "C3", "Ccl1", "Ccl2", "Ccl20", "Ccl24",
  "Ccl26", "Ccl3", "Ccl4", "Ccl5", "Ccl7", "Ccl8", "Cd55",
  "Cd9", "Csf1", "Csf2", "Csf2rb", "Ctnnb1", "Ctsb", "Cxcl1",
  "Cxcl10", "Cxcl12", "Cxcl16", "Cxcl2", "Cxcl3", "Cxcr2", "Dkk1",
  "Edn1", "Egf", "Egfr", "Ereg", "Esm1", "Ets2", "Fas",
  "Fgf1", "Fgf2", "Fgf7", "Gdf15", "Gem", "Gmfg", "Hgf",
  "Hmgb1", "Icam1", "Icam5", "Igf1", "Igfbp1", "Igfbp2", "Igfbp3",
  "Igfbp4", "Igfbp5", "Igfbp6", "Igfbp7", "Il10", "Il13", "Il15",
  "Il18", "Il1a", "Il1b", "Il2", "Il6", "Il6st", "Il7",
  "Inha", "Iqgap2", "Itga2", "Itpka", "Jun", "Kitl", "Lcp1",
  "Mif", "Mmp13", "Mmp10", "Mmp12", "Mmp14", "Mmp2", "Mmp3",
  "Mmp9", "Nap1l4", "Nrg1", "Pappa", "Pecam1", "Pgf", "Pigf",
  "Plat", "Plau", "Plaur", "Ptbp1", "Ptger2", "Ptges", "Rps6ka5",
  "Scamp4", "Selplg", "Sema3f", "Serpinb3c", "Serpine1", "Serpine2", "Spp1",
  "Spx", "Timp2", "Tnf", "Tnfrsf11b", "Tnfrsf1a", "Tnfrsf1b", "Tubgcp2",
  "Vegfa", "Vegfc", "Vgf", "Wnt16", "Wnt2"
)
stopifnot(length(unique(senmayo)) == 117)
gene_panels$SenMayo <- senmayo


# ---------------------------
# Reference Population and Gene Standardization
# ---------------------------

# Use one common reference population for scaling (both diets together).
# Keep all metadata rows, but define a provisional female matched cohort.
reference <- which(
  df$Phenotype_available %in% TRUE &
    df$Metadata_consistent %in% TRUE &
    as.character(df$Sex) == "F"
)

stopifnot(length(reference) > 1)
ref_mean <- rowMeans(Gene_matrix[, reference, drop = FALSE])
ref_sd <- apply(Gene_matrix[, reference, drop = FALSE], 1, sd)
variable <- is.finite(ref_sd) & ref_sd > 0
# Require measurable variation, no outcome-based feature selection.
Gene_z <- sweep(
  sweep(
    Gene_matrix[variable, , drop = FALSE],
    1,
    ref_mean[variable],
    "-"
  ),
  1,
  ref_sd[variable],
  "/"
)


# ---------------------------
# Gene Panel Coverage
# ---------------------------

# Coverage audit for each panel, including missing and constant genes.
coverage <- imap_dfr(gene_panels, function(genes, panel) {
  tibble(Panel = panel, Gene = unique(genes)) %>%
    mutate(
      Present = Gene %in% rownames(Gene_matrix),
      Used = Gene %in% rownames(Gene_z),
      Status = case_when(
        Used ~ "Used",
        Present ~ "Zero variance",
        TRUE ~ "Absent"
      )
    )
})
coverage_summary <- coverage %>%
  group_by(Panel) %>%
  summarise(
    Requested = n(),
    Present = sum(Present),
    Used = sum(Used),
    Coverage = Used / Requested,
    .groups = "drop"
  )

print(coverage_summary, n = Inf)


# ---------------------------
# Molecular Signature Scoring
# ---------------------------

score_matrix <- vapply(
  gene_panels,
  score_panel,
  numeric(ncol(Gene_z))
)

Scores <- as_tibble(score_matrix, .name_repair = "check_unique") %>%
  rename_with(~ paste0(.x, "_score")) %>%
  mutate(RNA_ID = colnames(Gene_z), .before = 1)
stopifnot(!all(is.na(Scores$SenMayo_score)))


# ---------------------------
# Individual Candidate Gene Extraction
# ---------------------------

# Extract individual genes (unstandardized log-scale proxies).
candidate_genes <- unique(c(
  unlist(
    gene_panels[names(gene_panels) != "SenMayo"],
    use.names = FALSE
  ),
  individual_markers
))
Candidates <- as_tibble(
  t(Gene_matrix[intersect(candidate_genes, rownames(Gene_matrix)), , drop = FALSE]),
  .name_repair = "check_unique"
) %>%
  rename_with(~ paste0("RNA_", .x)) %>%
  mutate(RNA_ID = colnames(Gene_matrix), .before = 1)


# ---------------------------
# Cdkn2a Transcript Annotation
# ---------------------------

# Preserve individual Cdkn2a transcripts for later isoform-specific review.
Cdkn2a_transcripts <- RNA_annotation %>%
  filter(Gene_Symbol == "Cdkn2a")


# ---------------------------
# Individual-Level Molecular Data Integration
# ---------------------------

# Couple phenotype, candidate expression and pathway scores.
df_molecular <- df %>%
  left_join(
    Scores,
    by = "RNA_ID",
    relationship = "one-to-one"
  ) %>%
  left_join(
    Candidates,
    by = "RNA_ID",
    relationship = "one-to-one"
  )

stopifnot(
  nrow(df_molecular) == nrow(df),
  identical(df_molecular$RNA_ID, df$RNA_ID)
)

# ---------------------------
# Analytical Population
# ---------------------------

df_analysis <- df_molecular[reference, ] %>% droplevels()
# Only the primary model requires LDL, HDL, TG, glucose and SenMayo.
df_primary <- df_analysis %>%
  drop_na(
    Age_months,
    Diet,
    Strain,
    LDL,
    HDL,
    Triglycerides,
    Glucose,
    SenMayo_score
  )

print(df_primary %>% count(Diet))
print(df_primary %>% summarise(N = n(), Strains = n_distinct(Strain)))


# ---------------------------
# Save the Files
# ---------------------------

# Export reproducible features, coverage and scaling parameters.
write_csv(
  df_molecular,
  file.path(output_dir, "BXD_molecular_features.csv")
)

write_csv(
  coverage,
  file.path(output_dir, "Gene_panel_coverage.csv")
)

write_csv(
  coverage_summary,
  file.path(output_dir, "Gene_panel_summary.csv")
)

write_csv(
  Cdkn2a_transcripts,
  file.path(output_dir, "Cdkn2a_transcripts.csv")
)

saveRDS(
  list(
    metadata = df_molecular,
    primary = df_primary,
    gene_expression = Gene_matrix,
    gene_z = Gene_z,
    panels = gene_panels,
    coverage = coverage,
    reference_IDs = df$RNA_ID[reference],
    scaling_mean = ref_mean,
    scaling_sd = ref_sd,
    lifespan = BXD$lifespan,
    phenotype = BXD$phenotype
  ),
  file.path(output_dir, "BXD_molecular_features.rds")
)
writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "Molecular_sessionInfo.txt")
)


# ---------------------------
# End of Script
# ---------------------------
