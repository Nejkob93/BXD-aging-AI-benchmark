# ---------------------------
# Script Name: 5_longevity_analysis.R
# Purpose: Relate strain-specific metabolic dietary responses to lifespan.
# Workflow:
#   1. Identify BXD strains with both phenotype and lifespan diet groups.
#   2. Adjust biomarkers for age within strain-diet cells.
#   3. Calculate HF-CD contrasts and test strain-level associations.
#   4. Export contrasts, results and figures.
# ---------------------------

library(tidyverse)

# ---------------------------
# Environment Setup
# ---------------------------

main_folder <- "C:/Users/Jakob/Desktop/Eval"
output_dir <- file.path(main_folder, "Output")

# ---------------------------
# Load datasets
# ---------------------------

BXD <- readRDS(file.path(output_dir, "BXD_molecular_features.rds"))
df <- readRDS(file.path(output_dir, "BXD_full_phenotype_cohort.rds"))
biomarkers <- c("LDL", "HDL", "Triglycerides", "Glucose")


# ---------------------------
# Strain-level Lifespan Contrasts
# ---------------------------

# The harvested mice and lifespan mice are distinct. Join by strain only
# after deriving diet-specific averages. Negative HF-CD means shorter life.
# Use explicit median columns, not the source's MeanDIff column.
Lifespan <- BXD$lifespan %>%
  filter(!is.na(CD), CD == HFD, str_detect(CD, "^BXD[0-9]+[a-z]?$")) %>%
  transmute(Strain = as.character(CD), CD_n = as.numeric(CD_n),
            HFD_n = as.numeric(HFD_n), CD_median = as.numeric(CD_median),
            HFD_median = as.numeric(HFD_median),
            Delta_lifespan = HFD_median - CD_median) %>%
  drop_na(CD_median, HFD_median)
stopifnot(!anyDuplicated(Lifespan$Strain))

# Require at least two harvested females per diet for each strain.
Strain_counts <- df %>%
  mutate(Strain = as.character(Strain)) %>%
  semi_join(Lifespan, by = "Strain") %>%
  count(Strain, Diet) %>%
  pivot_wider(names_from = Diet, values_from = n, values_fill = 0) %>%
  filter(CD >= 2, HF >= 2) %>%
  rename(CD_phenotype_n = CD, HF_phenotype_n = HF)

df_strains <- df %>%
  mutate(Strain = as.character(Strain)) %>%
  semi_join(Strain_counts, by = "Strain") %>%
  mutate(Cell = interaction(Strain, Diet, drop = TRUE)) %>%
  droplevels()


# ---------------------------
# Age Adjustment and Metabolic Contrasts
# ---------------------------

# Estimate a common age slope using within-cell age variation. Adjust all
# values to 12 months. A common age slope makes HF-CD contrasts independent
# of the chosen reference age, but the linear/common slope is an assumption.
for (biomarker in biomarkers) {
  model <- lm(reformulate(c("Age_months", "Cell"), response = biomarker),
              data = df_strains, na.action = na.fail)
  df_strains[[paste0(biomarker, "_adj")]] <-
    df_strains[[biomarker]] - coef(model)["Age_months"] *
    (df_strains$Age_months - 12)
}

Strain_deltas <- df_strains %>%
  group_by(Strain, Diet) %>%
  summarise(across(all_of(paste0(biomarkers, "_adj")), mean), .groups = "drop") %>%
  pivot_longer(ends_with("_adj"), names_to = "Biomarker", values_to = "Mean") %>%
  pivot_wider(names_from = Diet, values_from = Mean) %>%
  mutate(Biomarker = str_remove(Biomarker, "_adj$"), Delta = HF - CD) %>%
  select(Strain, Biomarker, Delta) %>%
  pivot_wider(names_from = Biomarker, values_from = Delta) %>%
  inner_join(Lifespan, by = "Strain", relationship = "one-to-one") %>%
  inner_join(Strain_counts, by = "Strain", relationship = "one-to-one")


# ---------------------------
# Strain-level Association Tests
# ---------------------------

# Unweighted Spearman correlations; uncertainty in cell means and lifespan
# estimates is not propagated. P-values are exploratory and approximate.
Longevity_results <- map_dfr(biomarkers, function(biomarker) {
  test <- cor.test(Strain_deltas[[biomarker]], Strain_deltas$Delta_lifespan,
                   method = "spearman", exact = FALSE)
  tibble(Biomarker = biomarker, N_strains = nrow(Strain_deltas),
         Rho = unname(test$estimate), P_value = test$p.value)
}) %>% mutate(FDR = p.adjust(P_value, method = "BH"))
print(Longevity_results, width = Inf)

Longevity_plot <- Strain_deltas %>%
  pivot_longer(all_of(biomarkers), names_to = "Biomarker", values_to = "Delta") %>%
  ggplot(aes(Delta, Delta_lifespan)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point() + facet_wrap(~ Biomarker, scales = "free_x") +
  theme_minimal() + labs(x = "Age-adjusted biomarker difference (HF - CD)",
                         y = "Median lifespan difference (HF - CD, days)",
                         title = "Strain-level metabolic response and longevity")
print(Longevity_plot)


# ---------------------------
# Save the Files
# ---------------------------

write_csv(Strain_deltas, file.path(output_dir, "Longevity_strain_deltas.csv"))
write_csv(Longevity_results, file.path(output_dir, "Longevity_associations.csv"))
ggsave(file.path(output_dir, "Longevity_associations.png"), Longevity_plot,
       width = 10, height = 7, dpi = 300)

# ---------------------------
# End of Script
# ---------------------------
