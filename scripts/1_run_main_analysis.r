library(MASS)
library(gamlss)
library(gamlss.dist)
library(mgcv)
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(rlang)
library(here)

BASE <- here::here()
input_folder <- file.path(BASE, "data/harmonization")
OUTPUT <- file.path(BASE, "outputs_indiv/base_analysis")

# Model settings
MIN_SUBJECTS_PER_GROUP <- 10
MIN_UNIQUE_AGES <- 4
GAMLSS_DF <- 3              # Cubic splines for fetal trajectories (23-38 weeks)
GAMLSS_ITERATIONS <- 150    # Increased buffer for df=3

# Quality control flags
SKIP_NONCONVERGED <- TRUE


NBOOT <- 50
# Create output directory if it doesn't exist
if (!dir.exists(OUTPUT)) {
  dir.create(OUTPUT, recursive = TRUE)
}



brain_features <- c( "Lateral_Ventricles_Volume", "Cerebellum_Volume", "Basal_Ganglia_Volume", "Brainstem_Volume", "Thalamus_Volume", "eCSF_Ventricles_total", "cGrey_Matter_Volume", "White_Matter_Volume")

age_seq <- seq(20, 39, length.out = 100)
centile_ranges <- c(1, 5,10, 50, 90, 95, 99)


get_and_process_df <- function(input_folder, qc_level) {
    if(qc_level == "All"){
        input_file <- file.path(input_folder, "harmonized_data_all.csv")
        flag_col <- "all"
    } else if(qc_level == "PoorPlus"){
        input_file <- file.path(input_folder, "harmonized_data_poor_plus.csv")
        flag_col <- "poor_plus" 
    } else if(qc_level == "AcceptPlus"){
        input_file <- file.path(input_folder, "harmonized_data_accept_plus.csv")
        flag_col <- "accept_plus"
    } else if(qc_level == "GroundTruth"){
        input_file <- file.path(input_folder, "harmonized_data_ground_truth.csv") # nolint
        flag_col <- "ground_truth"
    } else {
        stop("Invalid qc_level specified. Choose from 'All', 'PoorPlus', 'AcceptPlus', 'GroundTruth'.")
    }
    df <- read.csv(input_file, header = TRUE, stringsAsFactors = FALSE)
    df$QualityGroup <- df[[flag_col]]  # Add QualityGroup column based on flag_col
    # String True/False to logical
    df$QualityGroup <- as.logical(df$QualityGroup)
    names(df) <- gsub("\\.", "_", names(df))
 
    brain_features_harm <- paste0(brain_features, "_harm")
    df <- df %>% select(-all_of(brain_features))
    df <- df %>%
        rename_at(vars(all_of(brain_features_harm)),
                  ~ gsub("_harm$", "", .))


    return (df)
}


quality_groups <- c("All", "PoorPlus", "AcceptPlus")
ground_truth_group <- "GroundTruth"

for (y_var in brain_features) {
    cat(sprintf("\n--- Analyzing Region: %s ---\n", y_var))
    boot_centiles_all <- list()
    all_idx <- list()
    for (label in c(quality_groups, ground_truth_group)) {
        cat(sprintf(" Processing Quality Group: %s\n", label))
        df_sub <- get_and_process_df(input_folder, label)
        
        temp_df <- df_sub[, c("age_at_scan", "age_rounded", y_var, "QualityGroup")]
        colnames(temp_df)[3] <- "y_var"
        temp_df_false <- temp_df %>% filter(QualityGroup == FALSE)
        temp_df <- temp_df %>% filter(QualityGroup == TRUE)
        temp_df <- temp_df[complete.cases(temp_df), ]
        
        # Check sufficient data
        if (length(unique(temp_df$age_rounded)) < MIN_UNIQUE_AGES || 
            nrow(temp_df) < MIN_SUBJECTS_PER_GROUP) {
            cat(sprintf("\t Skipping %s: insufficient data (n=%d, unique_ages=%d)\n",
                        label, nrow(temp_df), length(unique(temp_df$age_rounded))))
            next
        }

        for (b in seq(1,NBOOT)) {
            cat(sprintf("  Bootstrap replicate: %d\n", b))
            samp_idx <- sample(
                    x       = seq_len(nrow(temp_df)),
                    size    = nrow(temp_df),
                    replace = TRUE,
                )
                
            temp_boot <- temp_df[samp_idx, , drop = FALSE]
            m4_b <- tryCatch(
                gamlss(
                    y_var ~ cs(age_rounded, df = GAMLSS_DF),
                    sigma.formula = ~ cs(age_rounded, df = GAMLSS_DF),
                    nu.formula    = ~ 1,
                    tau.formula   = ~ 1,
                    family = SHASH(),
                    data   = temp_boot,
                    method = RS(GAMLSS_ITERATIONS),
                    trace  = FALSE
                ),
                error = function(e) NULL
            )
            if (is.null(m4_b) || !m4_b$converged) {
                if (SKIP_NONCONVERGED) {
                    next  # skip this bootstrap replicate
                } else {
                    warning(sprintf("Bootstrap %d: model did not converge for %s - %s",
                                    b, i, label))
                    next
                }
            }

            
            cent_b <- suppressWarnings(centiles.pred(
            m4_b,
            xname = "age_rounded",
            xvalues = age_seq,
            cent = centile_ranges,
            plot = FALSE
            ))

            curve_df <- data.frame(
                    age_at_scan  = age_seq,
                    age_rounded  = age_seq,
                    Region       = y_var,
                    bootstrap_id = b,
                    qc=label,
                    cent_b
                )

            boot_centiles_all[[length(boot_centiles_all) + 1]] <- curve_df
            all_idx[[length(all_idx) + 1]] <- data.frame(
                bootstrap_id = b,
                qc = label,
                boot_idx = I(list(samp_idx))
            )
        }
    }
    combined_df <- bind_rows(boot_centiles_all)
    combined_idx <- bind_rows(all_idx)
    # Drop column "x"
    combined_df <- combined_df %>% select(-x)
    # combine_centiles into a single column
    combined_df <- combined_df %>%
    pivot_longer(cols = starts_with("X"),
                names_to = "centile",
                values_to = "value")  %>%
                #Rename centile0.05 to 5th, centile0.5 to 50th, centile0.95 to 95th
    mutate(centile = recode(centile,
                            "X1" = "1st",
                            "X5" = "5th",
                            "X10" = "10th",
                            "X50" = "50th",
                            "X90" = "90th",
                            "X95" = "95th",
                            "X99" = "99th")) 

    combined_df$centile <- factor(combined_df$centile, levels = c("1st", "5th", "10th", "50th", "90th", "95th", "99th"))
    
    # Save as csv combined_df
    output_file <- file.path(OUTPUT, paste0("original_analysis_", y_var, ".csv"))
    write.csv(combined_df, output_file, row.names = FALSE)
    output_file_idx <- file.path(OUTPUT, paste0("original_indices_", y_var, ".csv"))
    write.csv(combined_idx, output_file_idx, row.names = FALSE)
}

