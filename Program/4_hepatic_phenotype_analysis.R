# ---------------------------
# Script Name: 4_hepatic_phenotype_analysis.R
# Purpose: 
#   Test metabolic effect modification of hepatic phenotypes.
#
# Workflow:
#   1. Define the full female phenotype cohort.
#   2. Fit hepatic interaction models and technical sensitivity models.
#   3. Couple molecular signatures with hepatic injury.
#   4. Export results and the phenotype cohort for longevity analysis.
#
# Author: Jakob Lindh
# Date Created: 2026-11-25
# Email: jakob.lindh@outlook.com
# ---------------------------

library(tidyverse)
library(lme4)
library(lmerTest)

# ---------------------------
# Functions
# ---------------------------

standardize_biomarkers <- function(data, biomarkers) {
  data %>%
    mutate(across(all_of(biomarkers), ~ as.numeric(scale(.x)),
                  .names = "{.col}_z"))
}

# Compare nested ML models on identical animals. The joint null is
# that both LDL interaction coefficients are zero.
fit_hepatic <- function(endpoint, data, technical = FALSE) {
  analysis_data <- data %>%
    filter(is.finite(.data[[endpoint]]), .data[[endpoint]] > 0) %>%
    standardize_biomarkers(biomarkers) %>%
    mutate(log_outcome = log(.data[[endpoint]])) %>%
    droplevels()
  
  terms <- c("Age_months", "Diet", "LDL_z", "HDL_z",
             "Triglycerides_z", "Glucose_z", "(1 | Strain)")
  if (technical) {
    terms <- c(terms, "factor(MeasurementBatch)", "Hemolysis_high")
  }
  
  reduced <- lmerTest::lmer(
    reformulate(terms, response = "log_outcome"),
    data = analysis_data, REML = FALSE, na.action = na.fail
  )
  full <- lmerTest::lmer(
    reformulate(c(terms, "LDL_z:Triglycerides_z", "LDL_z:Glucose_z"),
                response = "log_outcome"),
    data = analysis_data, REML = FALSE, na.action = na.fail
  )
  stopifnot(identical(rownames(model.frame(reduced)),
                      rownames(model.frame(full))))
  test <- anova(reduced, full)
  b <- summary(full)$coefficients
  tibble(
    Endpoint = endpoint,
    Analysis = if (technical) "batch_hemolysis" else "base",
    N = nobs(full), Strains = n_distinct(analysis_data$Strain),
    LDL_beta = b["LDL_z", "Estimate"],
    LDL_TG_beta = b["LDL_z:Triglycerides_z", "Estimate"],
    LDL_TG_SE = b["LDL_z:Triglycerides_z", "Std. Error"],
    LDL_Glucose_beta = b["LDL_z:Glucose_z", "Estimate"],
    LDL_Glucose_SE = b["LDL_z:Glucose_z", "Std. Error"],
    Joint_chisq = test$Chisq[2], Joint_df = test$Df[2],
    Joint_p = test$`Pr(>Chisq)`[2],
    Singular = isSingular(full) || isSingular(reduced),
    Convergence_warning = length(full@optinfo$conv$lme4$messages) > 0 ||
      length(reduced@optinfo$conv$lme4$messages) > 0
  )
}


# ---------------------------
# Environment Setup
# ---------------------------

main_folder <- "C:/Users/Jakob/Desktop/Eval"
output_dir <- file.path(main_folder, "Output")

# ---------------------------
# Load datasets
# ---------------------------

BXD <- readRDS(
  file.path(output_dir, "BXD_molecular_features.rds")
)
names(BXD)

dim(BXD$phenotype)

table(BXD$phenotype$Pheno_Diet)
table(BXD$phenotype$Pheno_Sex)



stopifnot(!is.null(BXD$phenotype))
biomarkers <- c("LDL", "HDL", "Triglycerides", "Glucose")
endpoints <- c("ALT", "ASAT", "LiverPctBodyWeight")

# ---------------------------
# Full Phenotype Population
# ---------------------------

# Use colony IDs, not CaseID, to distinguish individual phenotype records.
# Retain animals without RNA data. Use complete core biomarkers.
df_phenotype <- BXD$phenotype %>%
  filter(Pheno_Sex == "F", Pheno_Diet %in% c("CD", "HF"),
         !is.na(ColonyID), ColonyID != "MISSING ID") %>%
  mutate(
    Age_months = Pheno_Age / 30.4375,
    Diet = factor(Pheno_Diet, levels = c("CD", "HF")),
    Strain = factor(Pheno_Strain),
    # Severe hemolysis flag; unrecorded hemolysis is not confirmed absent.
    Hemolysis_high = as.integer(str_detect(
      str_to_lower(coalesce(as.character(Hemolysis), "")), "high|\\+\\+"))
  ) %>%
  drop_na(Age_months, Strain, all_of(biomarkers)) %>%
  droplevels()

stopifnot(!anyDuplicated(df_phenotype$ColonyID))
print(count(df_phenotype, Diet))

# ---------------------------
# Hepatic Interaction Models
# ---------------------------

# ALT is primary; ASAT is complementary; relative liver weight is exploratory.
# Log outcomes reduce positive skew and give multiplicative interpretation.
Hepatic_results <- map_dfr(endpoints, function(endpoint) {
  bind_rows(fit_hepatic(endpoint, df_phenotype),
            fit_hepatic(endpoint, df_phenotype, technical = TRUE))
})
print(Hepatic_results, width = Inf)


# ---------------------------
# Molecular-Physiological Associations
# ---------------------------

# Separate from the full-cohort models: only RNA-linked animals are eligible.
# Fit each signature separately and adjust for the same additive biomarkers.
# This is exploratory association, not a mediation analysis.
df <- BXD$primary %>% standardize_biomarkers(biomarkers)
signatures <- c("SenMayo_score", "SASP_score", "Ketogenesis_score",
                "Fatty_Acid_Oxidation_score", "Lipogenesis_score")
Molecular_injury <- map_dfr(c("ALT", "ASAT"), function(endpoint) {
  map_dfr(signatures, function(signature) {
    d <- df %>% filter(is.finite(.data[[endpoint]]), .data[[endpoint]] > 0,
                       is.finite(.data[[signature]])) %>%
      mutate(log_outcome = log(.data[[endpoint]]))
    model <- lmerTest::lmer(
      reformulate(c("Age_months", "Diet", "LDL_z", "HDL_z",
                    "Triglycerides_z", "Glucose_z", signature, "(1 | Strain)"),
                  response = "log_outcome"),
      data = d, REML = FALSE, na.action = na.fail
    )
    b <- summary(model)$coefficients
    tibble(Endpoint = endpoint, Signature = signature, N = nobs(model),
           Beta = b[signature, "Estimate"], SE = b[signature, "Std. Error"],
           P_value = b[signature, "Pr(>|t|)"], Singular = isSingular(model))
  })
}) %>% mutate(FDR = p.adjust(P_value, method = "BH"))
print(Molecular_injury, width = Inf)

# ---------------------------
# Save the Files
# ---------------------------

write_csv(Hepatic_results, file.path(output_dir, "Hepatic_interactions.csv"))
write_csv(Molecular_injury, file.path(output_dir, "Molecular_injury.csv"))
saveRDS(df_phenotype, file.path(output_dir, "BXD_full_phenotype_cohort.rds"))

# ---------------------------
# End of Script
# ---------------------------
