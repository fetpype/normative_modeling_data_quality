
library(gamlss)
library(gamlss.dist)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggnewscale)
library(patchwork)
# ── Paths ──────────────────────────────────────────────────────────────────────
BASE <- here::here()
input_folder <- file.path(BASE, "data/harmonization")
OUTPUT       <- file.path(BASE, "outputs/plots_normative")
dir.create(OUTPUT, showWarnings = FALSE, recursive = TRUE)

settings <- c("All_raw", "All_harm", "GT_raw", "GT_harm")
# ────────────────────────────────────────────────────────────────────────────────

brain_features <- c(
    "eCSF_Ventricles_total")
    #, "cGrey_Matter_Volume", "White_Matter_Volume",
    #"Lateral_Ventricles_Volume", "Basal_Ganglia_Volume",
    #"Brainstem_Volume", "Thalamus_Volume"
#)

age_seq        <- seq(20, 39, length.out = 100)
centile_ranges <- c(1, 5, 10, 50, 90, 95, 99)

cohort_colors <- c(
    "MarsFet" = "#E64B35",
    "BCN"     = "#0072B5",
    "dHCP"    = "#E18727",
    "CHUV"    = "#20854E"
)
group_colors <- c(
    "1st"  = "gray60",
    "10th" = "gray30",
    "50th" = "black",
    "90th" = "gray30",
    "99th" = "gray60"
)
centile_linetypes <- c(
    "1st"  = "dashed",
    "10th" = "dashed",
    "50th" = "solid",
    "90th" = "dashed",
    "99th" = "dashed"
)

col_labels <- c(
    "All_raw"  = "All data + no harmonization",
    "All_harm" = "All data + ComBat",
    "GT_raw"   = "GT data + no harmonization",
    "GT_harm"  = "GT data + ComBat"
)

# ── Font sizes ─────────────────────────────────────────────────────────────────
mult <- 1.6
font_base        <- 13*mult  # axis tick labels, x-axis title; scales most elements
font_col_title   <- 16*mult  # column header labels (top row)
font_axis_y      <- 12*mult  # y-axis title (feature name + unit)
font_legend_text  <- 14*mult  # legend item labels
font_legend_title <- 15*mult  # "Cohort" legend title
# ────────────────────────────────────────────────────────────────────────────────


get_and_process_df <- function(input_folder, level) {
    if (level == "All_harm") {
        input_file <- file.path(input_folder, "harmonized_data_all.csv")
        flag_col   <- "all"
        col_harm   <- TRUE
    } else if (level == "GT_harm") {
        input_file <- file.path(input_folder, "harmonized_data_ground_truth.csv")
        flag_col   <- "ground_truth"
        col_harm   <- TRUE
    } else if (level == "All_raw") {
        input_file <- file.path(input_folder, "harmonized_data_all.csv")
        flag_col   <- "all"
        col_harm   <- FALSE
    } else if (level == "GT_raw") {
        input_file <- file.path(input_folder, "harmonized_data_all.csv")
        flag_col   <- "ground_truth"
        col_harm   <- FALSE
    } else {
        stop("Invalid level. Choose from 'All_raw', 'All_harm', 'GT_raw', 'GT_harm'.")
    }

    df <- read.csv(input_file, header = TRUE, stringsAsFactors = FALSE)
    df$QualityGroup <- as.logical(df[[flag_col]])
    names(df) <- gsub("\\.", "_", names(df))

    brain_features_harm <- paste0(brain_features, "_harm")
    if (!col_harm) {
        df <- df %>% select(-all_of(brain_features_harm))
    } else {
        df <- df %>%
            select(-all_of(brain_features)) %>%
            rename_with(~ gsub("_harm$", "", .), all_of(brain_features_harm))
    }
    df
}


fit_curves <- function(temp_df) {
    m <- tryCatch(
        gamlss(
            y_var ~ cs(age_rounded, df = 3),
            sigma.formula = ~cs(age_rounded, df = 3),
            nu.formula    = ~1,
            tau.formula   = ~1,
            family = SHASH(),
            data   = temp_df,
            method = RS(100),
            trace  = FALSE
        ),
        error = function(e) NULL
    )
    if (is.null(m) || !m$converged) return(NULL)

    cent <- suppressWarnings(centiles.pred(
        m,
        xname   = "age_rounded",
        xvalues = age_seq,
        cent    = centile_ranges,
        plot    = FALSE
    ))

    data.frame(age_rounded = age_seq, cent) %>%
        pivot_longer(starts_with("X"), names_to = "centile", values_to = "value") %>%
        mutate(centile = recode(centile,
            "X1"  = "1st",  "X5"  = "5th",  "X10" = "10th",
            "X50" = "50th", "X90" = "90th", "X95" = "95th", "X99" = "99th"
        )) %>%
        filter(!centile %in% c("x", "5th", "95th")) %>%
        mutate(centile = factor(centile, levels = c("1st", "10th", "50th", "90th", "99th")))
}


make_panel <- function(temp_df, curve_df, col_title, y_label, y_lim,
                       show_col_title, first_col, last_row) {
    p <- ggplot() +
        geom_point(
            data = temp_df,
            aes(x = age_at_scan, y = y_var, color = cohort),
            alpha = 1, size = 1.5
        ) +
        scale_color_manual(values = cohort_colors, name = "Cohort") +
        new_scale_color() +
        geom_line(
            data = curve_df,
            aes(x = age_rounded, y = value, linetype = centile, color = centile),
            linewidth = 1
        ) +
        scale_linetype_manual(values = centile_linetypes, guide = "none") +
        scale_color_manual(values = group_colors, guide = "none") +
        coord_cartesian(ylim = y_lim) +
        labs(
            title = if (show_col_title) col_title else NULL,
            x     = if (last_row) "Age at scan" else NULL,
            y     = y_label
        ) +
        theme_minimal(base_size = font_base) +
        theme(
            plot.title   = element_text(hjust = 0.5, size = font_col_title, face = "bold"),
            axis.text.x  = element_text(angle = 45, hjust = 1),
            axis.title.y = element_text(size = font_axis_y),
            legend.text  = element_text(size = font_legend_text),
            legend.title = element_text(size = font_legend_title, face = "bold")
        )

    if (!first_col) {
        p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
    }
    if (!last_row) {
        p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    }
    p
}


# Load each setting's data once
dfs <- setNames(
    lapply(settings, function(lvl) get_and_process_df(input_folder, lvl)),
    settings
)

# ── Main loop ──────────────────────────────────────────────────────────────────
all_panels    <- list()
active_rows   <- 0  # count of rows that produced panels (for height calculation)

for (feat_idx in seq_along(brain_features)) {
    feature    <- brain_features[feat_idx]
    first_row  <- feat_idx == 1
    last_row   <- feat_idx == length(brain_features)
    feat_label <- gsub("_", " ", feature)

    # Shared y range from data across all settings
    y_vals <- unlist(lapply(dfs, function(df) {
        df %>% filter(QualityGroup) %>% pull(all_of(feature)) %>% na.omit()
    }))
    y_lim <- range(y_vals)

    row_panels <- vector("list", length(settings))
    converged  <- TRUE

    for (i in seq_along(settings)) {
        level  <- settings[i]
        df_sub <- dfs[[level]]

        temp_df <- df_sub[, c("age_at_scan", "age_rounded", feature, "QualityGroup", "cohort")]
        colnames(temp_df)[3] <- "y_var"
        temp_df <- temp_df %>% filter(QualityGroup) %>% na.omit()

        curve_df <- fit_curves(temp_df)
        if (is.null(curve_df)) {
            warning(sprintf("Model did not converge for %s – %s", level, feature))
            converged <- FALSE
            break
        }
        cat(sprintf("Model converged for %s – %s\n", level, feature))

        first_col <- (i == 1)
        y_label   <- if (first_col) bquote(atop(.(feat_label), "Volume ["*mm^3*"]")) else NULL

        row_panels[[i]] <- make_panel(
            temp_df, curve_df,
            col_title      = col_labels[level],
            y_label        = y_label,
            y_lim          = y_lim,
            show_col_title = first_row,
            first_col      = first_col,
            last_row       = last_row
        )
    }

    if (!converged) {
        # Fill row with spacers so the grid stays intact
        row_panels <- lapply(seq_along(settings), function(i) plot_spacer())
    }

    all_panels <- c(all_panels, row_panels)
    active_rows <- active_rows + 1
}

combined <- wrap_plots(all_panels, nrow = active_rows, ncol = length(settings)) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

ggsave(
    filename = file.path(OUTPUT, "normative_all_features.svg"),
    plot     = combined,
    width    = 22,
    height   = 4 * active_rows,
    dpi      = 300
)
