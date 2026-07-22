library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(cowplot)

BASE <- here::here("outputs_indiv_noicv", "iterative_removal")
OUTPUT <- file.path(BASE, "plots")


if (!dir.exists(OUTPUT)) dir.create(OUTPUT, recursive = TRUE)

brain_features <- c(
    "eCSF_Ventricles_total"     = "eCSF Volume",
    "cGrey_Matter_Volume"       = "Cortical Gray Matter Volume",
    "White_Matter_Volume"       = "White Matter Volume",
    "Lateral_Ventricles_Volume" = "Lateral Ventricles Volume",
    "Cerebellum_Volume"         = "Cerebellum Volume",
    "Basal_Ganglia_Volume"      = "Basal Ganglia Volume",
    "Brainstem_Volume"          = "Brainstem Volume",
    "Thalamus_Volume"           = "Thalamus Volume"
)
centiles <- c("1st", "5th", "10th", "50th", "90th", "95th", "99th")
feature_names <- names(brain_features)
CONFIDENCE_LEVEL <- 0.95
lower_q <- (1 - CONFIDENCE_LEVEL) / 2
upper_q <- 1 - lower_q

plot_list <- list()
qc_data_global <- NULL

for (feature in feature_names) {
    cat(sprintf("Processing feature: %s\n", feature))

    df <- read.csv(file.path(BASE, paste0("iterative_analysis_", feature, ".csv")),
                   header = TRUE, stringsAsFactors = FALSE)

    df_E1 <- df %>%
        group_by(age_rounded, Region, centile) %>%
        mutate(
            OG       = mean(value[nsamp == "0"], na.rm = TRUE),
            E1       = OG - value,
            E1_norm  = (OG - value) / OG,
            GT       = OG
        ) %>%
        ungroup() %>%
        arrange(bootstrap_id, age_at_scan, Region, centile)

    df_avg <- df_E1 %>%
        rename(Percentile = centile, Group = nsamp) %>%
        mutate(
            Percentile  = factor(Percentile, levels = centiles),
            Group       = factor(Group, levels = as.character(sort(unique(as.numeric(as.character(df$nsamp)))))),
            E1_norm_abs = abs(E1_norm)
        ) %>%
        group_by(Region, bootstrap_id, Group, Percentile) %>%
        summarise(
            E1_mean          = mean(E1, na.rm = TRUE),
            GT               = mean(GT, na.rm = TRUE),
            E1_norm_mean2    = mean(E1_norm, na.rm = TRUE),
            E1_norm_abs_mean = mean(E1_norm_abs, na.rm = TRUE),
            min_qc           = min(min_qc, na.rm = TRUE),
            avg_qc           = mean(avg_qc, na.rm = TRUE),
            .groups = "drop"
        )

    df_plot <- df_avg %>%
        group_by(Region, Group, Percentile) %>%
        summarise(
            mean_E1_norm = mean(E1_norm_mean2, na.rm = TRUE),
            lower_CI     = quantile(E1_norm_mean2, probs = lower_q, na.rm = TRUE),
            upper_CI     = quantile(E1_norm_mean2, probs = upper_q, na.rm = TRUE),
            min_qc       = min(min_qc, na.rm = TRUE),
            avg_qc       = mean(avg_qc, na.rm = TRUE),
            .groups = "drop"
        )
    df_plot$nsamp <- 635 - as.numeric(as.character(df_plot$Group))

    df_plot2 <- df_plot %>%
        filter(nsamp >= 150, Percentile %in% c("5th", "50th"))

    # collect QC-vs-nsamp data once (same across features)
    if (is.null(qc_data_global)) {
        qc_data_global <- df_plot2 %>%
            select(nsamp, min_qc, avg_qc) %>%
            distinct() %>%
            arrange(nsamp)
    }

    p <- ggplot(df_plot2, aes(x = nsamp, y = mean_E1_norm)) +
        scale_x_reverse() +
        geom_ribbon(aes(ymin = lower_CI, ymax = upper_CI, group = Percentile),
                    fill = "black", alpha = 0.1) +
        geom_line(aes(linetype = Percentile), color = "black", linewidth = 1) +
        scale_linetype_manual(values = c("5th" = "dashed", "50th" = "solid"),
                              name = "Centile") +
        geom_vline(xintercept = c(598, 485, 314), linetype = "dashed", color = "grey60") +
        geom_hline(yintercept = 0, linetype = "solid", color = "black") +
        coord_fixed(ratio = diff(range(df_plot2$nsamp, na.rm = TRUE)) /
                            (2 * abs(min(df_plot2$lower_CI, na.rm = TRUE))),
                    ylim  = c(min(df_plot2$lower_CI, na.rm = TRUE),
                              -min(df_plot2$lower_CI, na.rm = TRUE))) +
        labs(x = expression(n[samp]), y = "Normalised E1 error",
             title = brain_features[[feature]]) +
        theme_bw(base_size = 16) +
        theme(axis.text.x  = element_text(angle = 45, hjust = 1),
              axis.text     = element_text(size = 14),
              axis.title    = element_text(size = 16),
              plot.title    = element_text(size = 16, face = "bold"),
              legend.position = "none")

    plot_list[[feature]] <- p
}

# ── 9th panel: min & mean QC vs nsamp ─────────────────────────────────────────
qc_long <- qc_data_global %>%
    pivot_longer(cols = c(min_qc, avg_qc),
                 names_to = "metric", values_to = "qc") %>%
    mutate(metric = recode(metric, "min_qc" = "Min QC", "avg_qc" = "Mean QC"),
           metric = factor(metric, levels = c("Mean QC", "Min QC")))

p_qc <- ggplot(qc_long, aes(x = nsamp, y = qc, color = metric, linetype = metric)) +
    scale_x_reverse() +
    geom_line(linewidth = 1) +
    scale_color_manual(values = c("Mean QC" = "#2166ac", "Min QC" = "#d6604d"),
                       name = "QC metric") +
    scale_linetype_manual(values = c("Mean QC" = "solid", "Min QC" = "dashed"),
                          name = "QC metric") +
    geom_vline(xintercept = c(598, 485, 314), linetype = "dashed", color = "grey60") +
    labs(x = expression(n[samp]), y = "QC score", title = "Dataset QC vs sample size") +
    coord_fixed(ratio = diff(range(qc_long$nsamp, na.rm = TRUE)) /
                        diff(range(qc_long$qc,    na.rm = TRUE))) +
    theme_bw(base_size = 16) +
    theme(axis.text.x  = element_text(angle = 45, hjust = 1),
          axis.text     = element_text(size = 14),
          axis.title    = element_text(size = 16),
          plot.title    = element_text(size = 16, face = "bold"),
          legend.position = "none")

plot_list[["qc"]] <- p_qc

# ── legends ───────────────────────────────────────────────────────────────────
p_leg_centile <- ggplot(
        data.frame(nsamp = 1, y = 0, Percentile = factor(c("5th", "50th"))),
        aes(x = nsamp, y = y, linetype = Percentile)) +
    geom_line(color = "black", linewidth = 1) +
    scale_linetype_manual(values = c("5th" = "dashed", "50th" = "solid"),
                          name = "Centile") +
    theme_void(base_size = 16) +
    theme(legend.position    = "bottom",
          legend.direction   = "horizontal",
          legend.title       = element_text(face = "bold", size = 16),
          legend.text        = element_text(size = 15),
          legend.key.width   = unit(2, "cm"))

p_leg_qc <- ggplot(qc_long, aes(x = nsamp, y = qc, color = metric, linetype = metric)) +
    geom_line(linewidth = 1) +
    scale_color_manual(values = c("Mean QC" = "#2166ac", "Min QC" = "#d6604d"),
                       name = "QC metric") +
    scale_linetype_manual(values = c("Mean QC" = "solid", "Min QC" = "dashed"),
                          name = "QC metric") +
    theme_void(base_size = 16) +
    theme(legend.position    = "bottom",
          legend.direction   = "horizontal",
          legend.title       = element_text(face = "bold", size = 16),
          legend.text        = element_text(size = 15),
          legend.key.width   = unit(2, "cm"))

leg_centile <- cowplot::get_legend(p_leg_centile)
leg_qc      <- cowplot::get_legend(p_leg_qc)
legend_row  <- cowplot::plot_grid(leg_centile, leg_qc, nrow = 1)

# ── assemble 3×3 grid + legend ────────────────────────────────────────────────
grid_3x3   <- wrap_plots(plot_list, ncol = 3)
final_plot <- cowplot::plot_grid(grid_3x3, legend_row,
                                 ncol = 1, rel_heights = c(9, 0.6))

ggsave(
    filename = "iterative_removal_grid.svg",
    plot     = final_plot,
    path     = OUTPUT,
    width    = 21,
    height   = 22,
    dpi      = 300
)
cat("Saved grid to", file.path(OUTPUT, "iterative_removal_grid.svg"), "\n")
