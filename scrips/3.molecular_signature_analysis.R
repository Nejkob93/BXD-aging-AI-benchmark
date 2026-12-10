# ---------------------------
# Script Name: 3.molecular_signature_analysis.R
# Purpose:
#   Characterize hepatic transcriptional signatures
#   associated with dietary exposure, circulating lipid
#   concentrations and glucose homeostasis.
#
#   Investigate whether triglyceride and glucose
#   concentrations modify the association between
#   circulating LDL cholesterol and hepatic
#   senescence-associated gene expression.
#
# Workflow:
#   1. Load molecular features and assess strain representation.
#   2. Summarize dietary differences and biomarker correlations.
#   3. Fit age- and strain-adjusted dietary models.
#   4. Test LDL interactions with triglycerides and glucose.
#   5. Visualize conditional associations and check model assumptions.
#   6. Assess sensitivity and exploratory molecular signatures.
#   7. Export results, figures and fitted models.
#
# Author: Jakob Lindh
# Date Created: 2026-11-25
# Email: jakob.lindh@outlook.com
# ---------------------------

# Load required packages
library(tidyverse)
library(lme4)
library(lmerTest)

# ---------------------------
# Functions
# ---------------------------

# Fit a random-intercept model and extract the dietary association.
fit_diet_model <- function(signature, data) {
  
  model_formula <- reformulate(
    c("Age_months", "Diet", "(1 | Strain)"),
    response = signature
  )
  
  model <- lmerTest::lmer(
    model_formula,
    data = data,
    REML = TRUE
  )
  
  coefficients <- summary(model)$coefficients
  estimate <- coefficients["DietHF", "Estimate"]
  se <- coefficients["DietHF", "Std. Error"]
  dof <- coefficients["DietHF", "df"]
  critical_value <- qt(0.975, df = dof)
  
  strain_variance <- as.numeric(VarCorr(model)$Strain[1, 1])
  residual_variance <- sigma(model)^2
  
  tibble(
    Signature = signature,
    N = nobs(model),
    Beta = estimate,
    SE = se,
    DF = dof,
    CI_lower = estimate - critical_value * se,
    CI_upper = estimate + critical_value * se,
    P_value = coefficients["DietHF", "Pr(>|t|)"],
    Strain_variance = strain_variance,
    Residual_variance = residual_variance,
    ICC = strain_variance / (strain_variance + residual_variance),
    Singular = isSingular(model)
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

df <- BXD$primary

df <- df %>%
  mutate(
    Diet = factor(Diet, levels = c("CD", "HF"))
  )


# ---------------------------
# Define Variables
# ---------------------------

biomarkers <- c("LDL", "HDL", "Triglycerides", "Glucose")

signatures <- names(df)[str_ends(names(df), "_score")]

stopifnot(
  all(c(biomarkers, "SenMayo_score", "Age_months", "Diet", "Strain") %in% names(df)),
  nlevels(df$Diet) == 2,
  !anyNA(df$Diet),
  !anyDuplicated(df$RNA_ID)
)

# Identify unavailable panels rather than silently fitting empty models.
unavailable_signatures <- signatures[
  !vapply(df[signatures], function(x) sum(is.finite(x)) > 1 &&
            isTRUE(sd(x[is.finite(x)]) > 0), logical(1))
]

print(unavailable_signatures) # character (0), passed the test
signatures <- setdiff(signatures, unavailable_signatures)
stopifnot("SenMayo_score" %in% signatures)


# ---------------------------
# Fixed-Effects Leverage Diagnostics
# ---------------------------

# Diagnose the earlier HC3 warning without using unstable covariance estimates.
model_diagnostic <- lm(
  SenMayo_score ~ Age_months + Diet + Strain,
  data = df,
  na.action = na.fail
)

Leverage <- df %>%
  mutate(Leverage = unname(hatvalues(model_diagnostic))) %>%
  select(RNA_ID, CaseID, Strain, Diet, Age_months, Leverage) %>%
  arrange(desc(Leverage))

print(filter(Leverage, Leverage > 0.99), width = Inf)


# ---------------------------
# Descriptive Statistics
# ---------------------------

Diet_summary <- df %>%
  group_by(Diet) %>%
  summarise(
    across(
      all_of(c(biomarkers, signatures)),
      ~ mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

print(Diet_summary, width = Inf)


# ---------------------------
# Molecular Signature Distributions
# ---------------------------

df_long <- df %>%
  pivot_longer(
    cols = all_of(signatures),
    names_to = "Signature",
    values_to = "Score"
  )

Distribution_plot <- ggplot(df_long, aes(Diet, Score, fill = Diet)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.4) +
  facet_wrap(~ Signature, scales = "free_y") +
  theme_minimal() +
  labs(title = "Hepatic molecular signatures by diet", y = "Mean gene z-score")

print(Distribution_plot)


# ---------------------------
# Age- and Strain-adjusted Dietary Associations
# ---------------------------

Diet_results <- map_dfr(
  signatures,
  fit_diet_model,
  data = df
)


# ---------------------------
# Multiple Testing Correction
# ---------------------------

Diet_results <- Diet_results %>%
  mutate(P_adjusted = p.adjust(P_value, method = "BH")) %>%
  arrange(P_value)

print(Diet_results, width = Inf)

# Singular fits indicate a boundary variance estimate; inspect before interpretation.                    
print(filter(Diet_results, Singular))

# None of the nine fitted dietary mixed-effects models were classified as singular.



# ---------------------------
# Visualize Adjusted Dietary Associations
# ---------------------------

Diet_plot <- ggplot(
  Diet_results,
  aes(x = Beta, y = reorder(Signature, Beta), color = P_adjusted < 0.05)
) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(
    aes(xmin = CI_lower, xmax = CI_upper),
    orientation = "y",
    width = 0.2
  ) +
  geom_point(size = 3) +
  scale_color_manual(
    values = c("TRUE" = "steelblue", "FALSE" = "grey50"),
    name = "FDR < 0.05"
  ) +
  theme_minimal() +
  labs(
    title = "Diet-associated hepatic molecular signatures",
    subtitle = "Adjusted for age with strain as random intercept",
    x = "Estimated HF - CD difference (95% CI)",
    y = NULL
  )

print(Diet_plot)


# ---------------------------
# Gene-Biomarker Correlations
# ---------------------------

Correlation_matrix <- cor(
  df[, signatures],
  df[, biomarkers],
  method = "spearman",
  use = "pairwise.complete.obs"
)

Correlation_long <- as.data.frame(Correlation_matrix) %>%
  rownames_to_column("Signature") %>%
  pivot_longer(
    -Signature,
    names_to = "Biomarker",
    values_to = "Correlation"
  )

Correlation_plot <- ggplot(
  Correlation_long,
  aes(Biomarker, Signature, fill = Correlation)
) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Correlation, 2))) +
  scale_fill_gradient2(
    low = "steelblue", mid = "white", high = "firebrick",
    midpoint = 0, limits = c(-1, 1)
  ) +
  theme_minimal() +
  labs(title = "Unadjusted Spearman correlations", x = NULL, y = NULL)

print(Correlation_plot)


# ---------------------------
# Standardize Metabolic Biomarkers
# ---------------------------

df <- df %>%
  mutate(
    across(
      all_of(biomarkers),
      ~ as.numeric(scale(.x)),
      .names = "{.col}_z"
    )
  )


# ---------------------------
# Primary Interaction Model
# ---------------------------

# ML is used for comparison of models with different fixed effects.
model_primary <- lmerTest::lmer(
  SenMayo_score ~
    Age_months + Diet +
    LDL_z + HDL_z + Triglycerides_z + Glucose_z +
    LDL_z:Triglycerides_z + LDL_z:Glucose_z +
    (1 | Strain),
  data = df,
  REML = FALSE,
  na.action = na.fail
)

print(summary(model_primary))
print(isSingular(model_primary))

Primary_results <- as.data.frame(summary(model_primary)$coefficients) %>%
  rownames_to_column("Term") %>%
  as_tibble()


# ---------------------------
# Joint Interaction Test
# ---------------------------

# Compare the additive and interaction models using maximum likelihood.
# The null hypothesis is that both LDL interaction coefficients are zero.
model_reduced <- update(
  model_primary,
  . ~ . - LDL_z:Triglycerides_z - LDL_z:Glucose_z
)

stopifnot(
  !isREML(model_primary),
  !isREML(model_reduced),
  identical(rownames(model.frame(model_primary)),
            rownames(model.frame(model_reduced)))
)

Interaction_test <- anova(model_reduced, model_primary)
print(Interaction_test)


# ---------------------------
# Biological Interpretation of Interaction Terms
# ---------------------------

# Plot population-level predictions from the fitted mixed model.
# Hold age at its mean, HDL and the other moderator at their means,
# diet at CD, and the strain random intercept at zero.
# Lines represent moderator values -1, 0 and +1 SD, not observed groups.
# Restrict LDL to the central 90% of its observed marginal distribution.
# Some combinations may still have limited joint support in the data.
# Confidence bands describe uncertainty in the fixed-effects mean,
# not prediction intervals for individual mice.

make_interaction_data <- function(moderator, model, data) {
  
  ldl_range <- quantile(data$LDL_z, c(0.05, 0.95))
  
  grid <- expand_grid(
    LDL_z = seq(ldl_range[1], ldl_range[2], length.out = 100),
    Moderator_z = c(-1, 0, 1)
  ) %>%
    mutate(
      Age_months = mean(data$Age_months),
      Diet = factor("CD", levels = levels(data$Diet)),
      HDL_z = 0,
      Triglycerides_z = 0,
      Glucose_z = 0
    )
  
  grid[[moderator]] <- grid$Moderator_z
  
  # Fixed-effects design matrix and coefficient covariance.
  fixed_terms <- delete.response(terms(reformulas::nobars(formula(model))))
  X <- model.matrix(fixed_terms, grid,
                    contrasts.arg = attr(getME(model, "X"), "contrasts"))
  beta <- fixef(model)
  X <- X[, names(beta), drop = FALSE]
  V <- as.matrix(vcov(model))[names(beta), names(beta), drop = FALSE]
  
  grid %>%
    mutate(
      Predicted = as.numeric(X %*% beta),
      SE = sqrt(pmax(0, rowSums((X %*% V) * X))),
      CI_lower = Predicted - qnorm(0.975) * SE,
      CI_upper = Predicted + qnorm(0.975) * SE,
      Moderator = factor(Moderator_z, levels = c(-1, 0, 1),
                         labels = c("Low (-1 SD)", "Mean", "High (+1 SD)"))
    )
}

TG_predictions <- make_interaction_data(
  "Triglycerides_z", model_primary, df
)

Glucose_predictions <- make_interaction_data(
  "Glucose_z", model_primary, df
)

# Use identical axes and colors to facilitate comparison.
interaction_colors <- c("Low (-1 SD)" = "steelblue",
                        "Mean" = "grey45",
                        "High (+1 SD)" = "firebrick")

interaction_limits <- range(c(
  TG_predictions$CI_lower, TG_predictions$CI_upper,
  Glucose_predictions$CI_lower, Glucose_predictions$CI_upper
))

make_interaction_plot <- function(data, moderator_label) {
  ggplot(data, aes(LDL_z, Predicted, color = Moderator, fill = Moderator)) +
    geom_ribbon(aes(ymin = CI_lower, ymax = CI_upper),
                alpha = 0.13, colour = NA) +
    geom_line(linewidth = 1) +
    scale_color_manual(values = interaction_colors) +
    scale_fill_manual(values = interaction_colors) +
    coord_cartesian(ylim = interaction_limits) +
    theme_minimal() +
    labs(
      title = paste("LDL x", moderator_label),
      subtitle = "Adjusted population-level predictions; CD at mean age and HDL",
      x = "LDL cholesterol (SD from cohort mean)",
      y = "Predicted SenMayo score",
      color = moderator_label,
      fill = moderator_label,
      caption = "Pointwise 95% Wald confidence intervals; other moderator at mean."
    )
}

TG_interaction_plot <- make_interaction_plot(TG_predictions, "Triglycerides")
Glucose_interaction_plot <- make_interaction_plot(Glucose_predictions, "Glucose")

print(TG_interaction_plot)
print(Glucose_interaction_plot)



# ---------------------------
# Random Effects Diagnostics
# ---------------------------

# Assess whether the estimated strain-level variance
# supports the random-intercept model specification.

Singularity_summary <- Diet_results %>%
  summarise(
    Models_fitted = n(),
    Singular_models = sum(Singular),
    Non_singular_models = sum(!Singular)
  )

print(Singularity_summary)

Diet_results %>%
  select(
    Signature,
    Strain_variance,
    Residual_variance,
    ICC,
    Singular
  ) %>%
  arrange(desc(ICC)) %>%
  print(n = Inf)


# ---------------------------
# Primary Model Diagnostics
# ---------------------------

# Inspect residual structure and convergence before interpreting inference.
print(model_primary@optinfo$conv$lme4$messages)

Diagnostic_data <- tibble(
  Fitted = fitted(model_primary),
  Residual = residuals(model_primary)
)

Residual_plot <- ggplot(Diagnostic_data, aes(Fitted, Residual)) +
  geom_point() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme_minimal() +
  labs(title = "Primary model: residuals versus fitted")

QQ_plot <- ggplot(Diagnostic_data, aes(sample = Residual)) +
  stat_qq() + stat_qq_line() + theme_minimal() +
  labs(title = "Primary model: residual Q-Q plot")

print(Residual_plot)
print(QQ_plot)       



# ---------------------------
# Fixed-Effects Sensitivity Analysis
# ---------------------------

# Restrict to strains represented under both diets. Conventional OLS
# intervals are descriptive sensitivity estimates, not cluster-robust inference.
paired_strains <- Strain_summary %>%
  filter(Both_diets) %>%
  pull(Strain)

df_paired <- df %>%
  filter(Strain %in% paired_strains) %>%
  droplevels()

Sensitivity_results <- map_dfr(signatures, function(signature) {
  
  if (nlevels(df_paired$Diet) != 2 || nrow(df_paired) < 4) {
    return(tibble(Signature = signature, N = nrow(df_paired), Beta = NA_real_))
  }
  
  model <- lm(
    reformulate(c("Age_months", "Diet", "Strain"), response = signature),
    data = df_paired
  )
  
  tibble(
    Signature = signature,
    N = nobs(model),
    Beta = unname(coef(model)["DietHF"])
  )
})

print(Sensitivity_results, n = Inf)  # EXPLAIN!!!


# ---------------------------
# Save the Files
# ---------------------------

write_csv(Strain_summary, file.path(output_dir, "Strain_summary.csv"))
write_csv(Leverage, file.path(output_dir, "Leverage_diagnostics.csv"))
write_csv(Diet_summary, file.path(output_dir, "Diet_summary.csv"))
write_csv(Diet_results, file.path(output_dir, "Diet_results_mixed.csv"))
write_csv(Correlation_long, file.path(output_dir, "Gene_biomarker_correlations.csv"))
write_csv(Primary_results, file.path(output_dir, "Primary_interaction_results.csv"))
write_csv(Sensitivity_results, file.path(output_dir, "Diet_fixed_effects_sensitivity.csv"))

write_csv(
  as.data.frame(Interaction_test) %>% rownames_to_column("Model"),
  file.path(output_dir, "Joint_interaction_test.csv")
)

ggsave(file.path(output_dir, "Molecular_signature_distributions.png"),
       Distribution_plot, width = 12, height = 8, dpi = 300)
ggsave(file.path(output_dir, "Diet_associations_mixed.png"),
       Diet_plot, width = 10, height = 6, dpi = 300)
ggsave(file.path(output_dir, "Gene_biomarker_correlations.png"),
       Correlation_plot, width = 10, height = 7, dpi = 300)
ggsave(file.path(output_dir, "Primary_residuals.png"),
       Residual_plot, width = 7, height = 5, dpi = 300)
ggsave(file.path(output_dir, "Primary_QQ.png"),
       QQ_plot, width = 7, height = 5, dpi = 300)

saveRDS(
  list(
    data = df,
    diet_results = Diet_results,
    primary_model = model_primary,
    reduced_model = model_reduced,
    interaction_test = Interaction_test,
    sensitivity = Sensitivity_results
  ),
  file.path(output_dir, "BXD_molecular_analysis.rds")
)

writeLines(capture.output(sessionInfo()),
           file.path(output_dir, "Molecular_analysis_sessionInfo.txt"))


# ---------------------------
# End of Script
# ---------------------------

