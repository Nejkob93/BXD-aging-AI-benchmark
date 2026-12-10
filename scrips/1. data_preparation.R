# ---------------------------
# Script Name: 1_data_preparation.R
# Purpose:
#   Prepare and integrate hepatic transcriptomic,
#   multiomic, phenotypic and lifespan data for
#   subsequent statistical analysis.
#
# Workflow:
#   1. Import RNA-seq and supplementary data.
#   2. Extract and validate identifiers, metadata and phenotypes.
#   3. Integrate RNA and phenotype records; audit discrepancies.
#   4. Extract and validate the transcript expression matrix.
#   5. Export structured data and completeness reports.
#
# Output:
#   Integrated individual-level RNA and phenotype data,
#   transcript-level expression matrix, transcript
#   annotations, separately structured multiomic
#   phenotypes and strain-level lifespan summaries.
#
# Author: Jakob Lindh
# Date Created: 2026-11-25
# Email: jakob.lindh@outlook.com
# ---------------------------

# Load required packages
library(tidyverse)
library(readxl)


# ---------------------------
# Environment Setup
# ---------------------------
main_folder <- "C:/Users/Jakob/Desktop/Eval"
output_dir <- file.path(main_folder, "Output")
data_folder <- file.path(main_folder, "Data")


# ---------------------------
# Load datasets
# ---------------------------

# RNA-seq expression data
RNA <- read_tsv(
  file.path(data_folder, 
            "GSE310411_Log2_all_aging_liver_samples_RW_UTHSC_12-30-17.txt.gz"),
  col_names = FALSE,
  col_types = cols(.default = col_character()),
  skip_empty_rows = FALSE
)

# Supplementary data
supplement_path <- file.path(
  data_folder, "NIHMS1743558-supplement-2.xlsx"
)

supplement_sheets <- c(
  "3_OrganWt_and_BloodMetabolites",
  "5_Lifespan_Data_Summary"
)

supplement <- setNames(
  lapply(supplement_sheets, function(sheet) {
    read_excel(supplement_path, sheet = sheet)
  }),
  supplement_sheets
)


# ---------------------------
# RNA Data Extraction
# ---------------------------

# Verify source layout before assigning metadata names.
stopifnot(
  ncol(RNA) == 160,
  identical(
    trimws(as.character(unlist(RNA[42:51, 10], use.names = FALSE))),
    c("GN_ID", "Tissue", "Diet", "Strain", "Age(days)", "Sex",
      "GN SampleID", "RAW Sample File ID:", "Jesse Sample ID Original:",
      "FM CaseID")
  )
)

RNA_metadata <- as.data.frame(
  t(RNA[42:51, 11:160])
)

colnames(RNA_metadata) <- c(
  "RNA_ID",
  "Tissue",
  "Diet", #HF=High-Fat, CD=Chow Diet (Standard diet)
  "Strain",
  "Age",
  "Sex",
  "RNA_SampleID",
  "RawFileID",
  "OriginalSampleID",
  "CaseID"
)

RNA_metadata <- RNA_metadata %>%
  as_tibble() %>%
  mutate(
    Age = as.numeric(Age),
    Age_months = Age / 30.4375,
    Diet = factor(Diet),
    Sex = factor(Sex),
    Strain = factor(Strain)
  )


# ---------------------------
# Phenotypic Data Extraction from Supplement
# ---------------------------

Phenotype_raw <- supplement[["3_OrganWt_and_BloodMetabolites"]]
Phenotype <- Phenotype_raw

# Define biomarkers of interest
biomarkers <- c(
  "HDL",
  "LDL",
  "Triglycerides",
  "Glucose",
  "TotalChol",
  "FFA",
  "ALT",
  "ASAT",
  "Bilirubin",
  "BileAcids",
  "WeightBody",
  "WeightLiver",
  "LiverPctBodyWeight"
)

# Select relevant variables
Phenotype <- Phenotype %>%
  select(
    IDCase,
    IDFemaleAgingColony,
    EarTagNumberCurrent,
    EarTagNumberOriginal,
    Strain,
    DietCode,
    Sex,
    AgeAtDeath,
    AgeCohort,
    MeasurementBatch,
    Hemolysis,
    all_of(biomarkers)
  ) %>%
  rename(
    CaseID = IDCase,
    ColonyID = IDFemaleAgingColony,
    Pheno_Strain = Strain,
    Pheno_Diet = DietCode,
    Pheno_Sex = Sex,
    Pheno_Age = AgeAtDeath
  ) %>%
  mutate(
    CaseID = trimws(as.character(CaseID)),
    Pheno_Age = as.numeric(Pheno_Age),
    across(
      all_of(biomarkers),
      ~ as.numeric(as.character(.x))
    )
  ) %>%
  filter(!is.na(CaseID), CaseID != "")

# Retain the full phenotype cohort for later injury and lifespan analyses.
Phenotype_all <- Phenotype

# Only records with CaseID can be considered for RNA integration.
Phenotype <- Phenotype %>%
  filter(!is.na(CaseID), CaseID != "")

# ---------------------------
# ID overlap between RNA, and Supplement
# ---------------------------

RNA_metadata <- RNA_metadata %>%
  mutate(
    CaseID = trimws(as.character(CaseID)),
    RNA_ID = as.character(RNA_ID),
    Diet = factor(Diet, levels = c("CD", "HF"))
  )

# Check for duplicated animal identifiers
RNA_duplicates <- RNA_metadata %>%
  count(CaseID) %>%
  filter(n > 1)

Phenotype_duplicates <- Phenotype %>%
  count(CaseID) %>%
  filter(n > 1)

# The source workbook contains a duplicated CaseID outside the RNA cohort.
# Do not deduplicate the full phenotype cohort or guess animal identity.
print(Phenotype_duplicates)

Phenotype_ID_conflicts <- Phenotype %>%
  semi_join(Phenotype_duplicates, by = "CaseID")

# Only duplicate keys relevant to the RNA join make that join ambiguous.
Phenotype_matched <- Phenotype %>%
  semi_join(RNA_metadata, by = "CaseID")

# Prevent ambiguous many-to-many joins
stopifnot(
  nrow(RNA_duplicates) == 0,
  !anyDuplicated(Phenotype_matched$CaseID),
  !anyNA(RNA_metadata$CaseID),
  all(nzchar(RNA_metadata$CaseID)),
  !anyNA(RNA_metadata$RNA_ID),
  all(nzchar(RNA_metadata$RNA_ID)),
  !anyDuplicated(RNA_metadata$RNA_ID)
)

# Number of shared identifiers
shared_IDs <- intersect(
  RNA_metadata$CaseID,
  Phenotype$CaseID
)

length(shared_IDs)
# > 125


# ---------------------------
# Individual-level Data Integration, the df
# ---------------------------

df <- RNA_metadata %>%
  left_join(
    Phenotype %>%
      mutate(Phenotype_available = TRUE),
    by = "CaseID",
    relationship = "one-to-one"
  ) %>%
  mutate(
    Phenotype_available = replace_na(
      Phenotype_available, FALSE
    )
  )

dim(df)

table(df$Phenotype_available)


# ---------------------------
# Metadata Consistency Check
# ---------------------------

df <- df %>%
  mutate(
    Age_difference = Age - Pheno_Age,
    
    Age_match = Age == Pheno_Age,
    
    Strain_match =
      as.character(Strain) == Pheno_Strain,
    
    Diet_match =
      as.character(Diet) == Pheno_Diet,
    
    Sex_match =
      as.character(Sex) == Pheno_Sex,
    
    Metadata_consistent =
      Age_match &
      Strain_match &
      Diet_match &
      Sex_match
  )

# Identify discrepancies
Metadata_discrepancies <- df %>%
  filter(
    Phenotype_available,
    is.na(Metadata_consistent) |
      !Metadata_consistent
  ) %>%
  select(
    RNA_ID,
    CaseID,
    Strain,
    Pheno_Strain,
    Diet,
    Pheno_Diet,
    Sex,
    Pheno_Sex,
    Age,
    Pheno_Age,
    Age_difference
  )

print(Metadata_discrepancies, width = Inf)


# ---------------------------
# RNA Expression Extraction
# ---------------------------

# Extract transcript annotation
stopifnot(
  identical(
    trimws(as.character(unlist(RNA[52, 1:10], use.names = FALSE))),
    c("Index", "#chrom", "st", "end", "accession", "gene_strand",
      "Ensembl.ID", "Gene.Symbol", "BioType", "Description")
  )
)

RNA_annotation <- RNA[53:nrow(RNA), 1:10]

colnames(RNA_annotation) <- c(
  "Index",
  "Chromosome",
  "Start",
  "End",
  "Accession",
  "Strand",
  "Ensembl_ID",
  "Gene_Symbol",
  "Biotype",
  "Description"
)

# Extract expression measurements
RNA_expression <- RNA[53:nrow(RNA), 11:160]

# Assign unique sample identifiers
colnames(RNA_expression) <- RNA_metadata$RNA_ID

# Convert expression measurements to numeric
RNA_expression <- RNA_expression %>%
  mutate(across(everything(), as.numeric))

# Convert to numeric matrix
RNA_matrix <- as.matrix(RNA_expression)

# Assign transcript identifiers
rownames(RNA_matrix) <- RNA_annotation$Accession

# Verify correspondence
stopifnot(
  all(is.finite(RNA_matrix)),
  nrow(RNA_matrix) == nrow(RNA_annotation),
  ncol(RNA_matrix) == nrow(RNA_metadata),
  identical(
    colnames(RNA_matrix),
    RNA_metadata$RNA_ID
  )
)

dim(RNA_matrix)


# Number of unique gene symbols
n_distinct(
  RNA_annotation$Gene_Symbol,
  na.rm = TRUE
)

# Expression matrix completeness
sum(is.na(RNA_matrix))

# Expression range
range(RNA_matrix, na.rm = TRUE)

# ---------------------------
# Data Completeness
# ---------------------------

Completeness <- df %>%
  filter(Phenotype_available) %>%
  summarise(
    across(
      all_of(biomarkers),
      ~ sum(!is.na(.x))
    )
  ) %>%
  pivot_longer(
    everything(),
    names_to = "Biomarker",
    values_to = "Available"
  ) %>%
  mutate(
    Total = sum(df$Phenotype_available),
    Missing = Total - Available,
    Completeness_pct = 100 * Available / Total
  )

print(Completeness, n = Inf)



# ---------------------------
# Save the files
# ---------------------------

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

saveRDS(
  list(
    metadata = df,
    annotation = RNA_annotation,
    expression = RNA_matrix,
    phenotype = Phenotype_all,
    phenotype_raw = Phenotype_raw,
    lifespan = supplement[["5_Lifespan_Data_Summary"]]
  ),
  file.path(output_dir, "BXD_integrated.rds")
)

write_csv(
  df,
  file.path(output_dir, "RNA_integrated_metadata.csv")
)

write_csv(
  Metadata_discrepancies,
  file.path(output_dir, "Metadata_discrepancies.csv")
)

write_csv(
  Completeness,
  file.path(output_dir, "Biomarker_completeness.csv")
)

write_csv(
  Phenotype_ID_conflicts,
  file.path(output_dir, "Phenotype_ID_conflicts.csv")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "Data_preparation_sessionInfo.txt")
)

# ---------------------------
# End of Script
# ---------------------------
