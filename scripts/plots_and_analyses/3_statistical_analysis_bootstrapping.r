library(dplyr)
library(ggplot2)
library(cowplot)
library(patchwork)
library(nlme)
library(tibble)

brain_features <- c("eCSF_Ventricles_total", "cGrey_Matter_Volume", "White_Matter_Volume", "Lateral_Ventricles_Volume", "Cerebellum_Volume",  "Basal_Ganglia_Volume", "Brainstem_Volume", "Thalamus_Volume")


BASE <- here::here("outputs_indiv_noicv", "bootstrap_qc_tiers_noicv_wider2")
input_folder <- BASE
output_file <- file.path(BASE, "table_bootstrapping_results.csv")

fit_one_cell <- function(dat) {
  dat <- dat %>%
    mutate(
      age2        = age_at_scan^2,
      nsamp_factor = factor(nsamp)
    )

  # LME (continuous QC + nsamp, with interaction and heteroscedasticity by nsamp)
  fit <- lme(
    value ~ age_at_scan + age2 + target_quality * nsamp,
    random  = ~ 1 | bootstrap_id,
    weights = varIdent(form = ~ 1 | nsamp_factor),
    data    = dat,
    method  = "REML"
  )
  # Add also structure of heteroscedasticity by nsamp

  sigma_nsamp <- fit$modelStruct$varStruct
  tt   <- summary(fit)$tTable       # fixed effects table
  mu_y <- mean(dat$value, na.rm = TRUE)
  

# I assume I do: correction *3 of p-value -> Bonferroni correction across 3CI comparisons.
# multiplication by 0.5 and 150 for rel_effect size to have a relative effect size across contiguous groups
# that have different ranges.
  tibble(
    slope_target_quality     = tt["target_quality", "Value"],
    p_target_quality         = min(tt["target_quality", "p-value"]*3,1),
    slope_nsamp               = tt["nsamp", "Value"],
    p_nsamp                  = min(tt["nsamp", "p-value"]*3,1),
    slope_tq_nsamp            = tt["target_quality:nsamp", "Value"],
    p_tq_nsamp               = min(tt["target_quality:nsamp", "p-value"]*3,1),
    rel_effect_target_quality = tt["target_quality", "Value"] / mu_y,
    rel_effect_nsamp          = tt["nsamp", "Value"] / mu_y,
    sigma_nsamp_200               = 1,
    sigma_nsamp_350               = 1+sigma_nsamp[1],
    sigma_nsamp_500               = 1+sigma_nsamp[2],
    sigma_nsamp_650               = 1+sigma_nsamp[3]
  )
}

df_tot <- data.frame()
for (features in brain_features) {
    df <- read.csv(file.path(input_folder, paste0("bootstrapped_curves_", features,".csv")))
    df$centile <- factor(df$centile, levels = c("5th", "50th", "95th"))
    df$age2 <- df$age_at_scan^2
    results_lme <- df %>%
      group_by(Region, centile) %>%
      group_modify(~ fit_one_cell(.x)) %>%
      ungroup()
    df_tot <- rbind(df_tot, results_lme)
}
# For numeric columns, do round(,2) if > 0 and other wise keep as is
df_tot <- df_tot %>%
  mutate(across(where(is.numeric), ~ ifelse(abs(.x) > 0.5, round(.x, 2), .x)))

write.csv(df_tot, output_file, row.names = FALSE)