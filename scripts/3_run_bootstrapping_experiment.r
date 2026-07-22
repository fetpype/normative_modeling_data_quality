library(MASS)
library(gamlss)
library(gamlss.dist)
library(mgcv)
library(dplyr)
library(tidyr)

BASE <- here::here()
OUTPUT <- file.path(BASE, "outputs_indiv/bootstrap_qc")
SAMPLES <- c(150, 250, 314)
NBOOT   <- 20

if (!dir.exists(OUTPUT)) dir.create(OUTPUT, recursive = TRUE)

HARM_DIR <- file.path(BASE, "data/harmonization")

# target_qc = NA  →  use the tier's own mean (computed at load time)
# target_qc = <value>  →  use that value as the lambda target
QC_TIERS <- list(
  All         = list(file = "harmonized_data_all.csv",          threshold = 0,    target_qc = 2.0),
  PoorPlus    = list(file = "harmonized_data_poor_plus.csv",    threshold = 0.95, target_qc = 2.5),
  AcceptPlus  = list(file = "harmonized_data_accept_plus.csv",  threshold = 1.95, target_qc = 3.0),
  GroundTruth = list(file = "harmonized_data_ground_truth.csv", threshold = 2.70, target_qc = 3.25)
)

brain_features <- c(
  "eCSF_Ventricles_total", "cGrey_Matter_Volume", "White_Matter_Volume",
  "Lateral_Ventricles_Volume", "Cerebellum_Volume", "Basal_Ganglia_Volume",
  "Brainstem_Volume", "Thalamus_Volume"
)

age_seq <- seq(20, 39, length.out = 100)

# ── helpers ───────────────────────────────────────────────────────────────────

load_tier <- function(tier_def, harm_dir) {
  df <- read.csv(file.path(harm_dir, tier_def$file))
  names(df) <- gsub("\\.", "_", names(df))
  df$age_rounded <- round(df$age_at_scan, 2)
  df[df$qcglobal >= tier_def$threshold, ]
}

weighted_mean_qc <- function(lambda, data) {
  w <- exp(lambda * data$qcglobal)
  sum(w / sum(w) * data$qcglobal)
}

solve_lambda <- function(target, data) {
  f      <- function(l) weighted_mean_qc(l, data) - target
  bounds <- c(-10, 10)
  for (i in seq_len(20)) {
    if (f(bounds[1]) * f(bounds[2]) <= 0) break
    bounds <- bounds * 1.5
  }
  if (f(bounds[1]) * f(bounds[2]) > 0)
    stop(sprintf("Cannot bracket lambda for target_qc = %.3f", target))
  uniroot(f, bounds)$root
}

# ── pre-compute tier target_qc values (for factor levels and lambda) ──────────

TIER_TARGET_QC <- sapply(names(QC_TIERS), function(tier_name) {
  tier_def  <- QC_TIERS[[tier_name]]
  df        <- load_tier(tier_def, HARM_DIR)
  if (is.na(tier_def$target_qc)) mean(df$qcglobal) else tier_def$target_qc
})
qc_std <- sapply(names(QC_TIERS), function(tier_name) {
  tier_def  <- QC_TIERS[[tier_name]]
  df        <- load_tier(tier_def, HARM_DIR)
  sd(df$qcglobal)
})
cat("Tier target QC values:\n")
print(round(TIER_TARGET_QC, 3))
cat("Tier QC standard deviations:\n")
print(round(qc_std, 3))

# ── main loop ─────────────────────────────────────────────────────────────────

for (y_var in brain_features) {
  cat("Processing:", y_var, "\n")
  all_curves <- list()
  all_idx    <- list()
  
  for (tier_name in names(QC_TIERS)) {
    tier_def  <- QC_TIERS[[tier_name]]
    df        <- load_tier(tier_def, HARM_DIR)
    target_qc <- round(TIER_TARGET_QC[[tier_name]], 3)
    lambda    <- solve_lambda(target_qc, df)
    qc_probs  <- exp(lambda * df$qcglobal)
    qc_probs  <- qc_probs / sum(qc_probs)

    cat(sprintf("  %s  n=%-4d  target_qc=%.3f  lambda=%.4f\n",
                tier_name, nrow(df), target_qc, lambda))

    for (nsamp in SAMPLES) {
      if (nsamp > nrow(df)) {
        cat(sprintf("    Skipping nsamp=%d: exceeds tier size (%d)\n", nsamp, nrow(df)))
        next
      }
      cat(sprintf("    nsamp=%d  (%d bootstraps)\n", nsamp, NBOOT))

      for (b in seq_len(NBOOT)) {
        boot_idx <- sample(seq_len(nrow(df)), size = nsamp, replace = TRUE, prob = qc_probs)
        df_boot  <- df[boot_idx, c("age_rounded", y_var), drop = FALSE]
        colnames(df_boot) <- c("age", "y_var")

        fit <- tryCatch(
          gamlss(
            y_var ~ cs(age, df = 3),
            sigma.formula = ~ cs(age, df = 3),
            nu.formula    = ~ 1,
            tau.formula   = ~ 1,
            family = SHASH(),
            data   = df_boot,
            method = RS(150),
            trace  = FALSE
          ),
          error = function(e) {
            cat(sprintf("    GAMLSS failed %s/%s nsamp=%d b=%d: %s\n",
                        y_var, tier_name, nsamp, b, e$message))
            NULL
          }
        )

        if (is.null(fit) || !fit$converged) next

        cent_b <- suppressWarnings(centiles.pred(
          fit, xname = "age", xvalues = age_seq,
          cent = c(5, 50, 95), plot = FALSE
        ))

        all_curves[[length(all_curves) + 1]] <- data.frame(
          age_at_scan    = age_seq,
          age_rounded    = age_seq,
          Region         = y_var,
          cent_b,
          bootstrap_id   = b,
          qc_tier        = tier_name,
          target_quality = target_qc,
          nsamp          = nsamp
        )

        all_idx[[length(all_idx) + 1]] <- data.frame(
          bootstrap_id = b,
          qc_tier      = tier_name,
          nsamp        = nsamp,
          target_qc    = target_qc,
          realized_qc  = mean(df$qcglobal[boot_idx]),
          lambda       = lambda,
          boot_idx     = I(list(boot_idx))
        )
      }
    }
  }

  combined_df  <- bind_rows(all_curves)
  combined_idx <- bind_rows(all_idx)

  combined_df <- combined_df %>%
    select(-x) %>%
    pivot_longer(cols = starts_with("X"), names_to = "centile", values_to = "value") %>%
    mutate(centile = recode(centile, "X5" = "5th", "X50" = "50th", "X95" = "95th"))

  combined_df$centile         <- factor(combined_df$centile,         levels = c("5th", "50th", "95th"))
  combined_df$qc_tier         <- factor(combined_df$qc_tier,         levels = names(QC_TIERS))

  combined_df$target_quality  <- factor(combined_df$target_quality,  levels = as.character(round(TIER_TARGET_QC, 3)))
  combined_df$nsamp           <- factor(combined_df$nsamp,           levels = as.character(SAMPLES))

  write.csv(combined_df,  file.path(OUTPUT, paste0("bootstrapped_curves_",  y_var, ".csv")), row.names = FALSE)
  write.csv(combined_idx, file.path(OUTPUT, paste0("bootstrapped_indices_", y_var, ".csv")), row.names = FALSE)
}
