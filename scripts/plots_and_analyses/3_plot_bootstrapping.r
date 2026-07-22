library(dplyr)
library(ggplot2)
library(cowplot)
library(patchwork)

brain_features <- c(
    "eCSF_Ventricles_total"     = "eCSF Volume",
    "cGrey_Matter_Volume"       = "Cortical Gray Matter Volume",
    "White_Matter_Volume"       = "White Matter Volume",
    #"Cerebellum_Volume"         = "Cerebellum Volume",
    #"Lateral_Ventricles_Volume" = "Lateral Ventricles Volume"
    "Basal_Ganglia_Volume"      = "Basal Ganglia Volume",
    "Brainstem_Volume"          = "Brainstem Volume",
    "Thalamus_Volume"           = "Thalamus Volume"
)
feature_names <- names(brain_features)
out_path <- "all_features_final_plot_6ft.svg"

BASE <- here::here("outputs_indiv_noicv", "bootstrap_qc_tiers_noicv_wider2")

# Derived from data on first read — no hardcoding needed
qc_levels    <- NULL
nsamp_levels <- NULL
qc_ref       <- NULL   # middle QC tier used for the "all nsamp" panel

plot_list <- list()

for (i in seq_along(feature_names)) {
    feature  <- feature_names[i]
    is_first <- i == 1
    is_last  <- i == length(feature_names)

    combined_df <- read.csv(paste0(BASE, "bootstrapped_curves_", feature, ".csv"))
    combined_df$centile <- factor(combined_df$centile, levels = c("5th", "50th", "95th"))

    # derive levels from qc_tier (always valid) and nsamp
    if (is.null(qc_levels)) {
        tier_order <- c("All", "PoorPlus", "AcceptPlus", "GroundTruth")
        qc_levels  <- tier_order[tier_order %in% unique(combined_df$qc_tier)]

    }
    if (is.null(nsamp_levels))
        nsamp_levels <- as.character(sort(as.numeric(unique(combined_df$nsamp))))
    if (is.null(qc_ref))
        qc_ref <- qc_levels[ceiling(length(qc_levels) / 2)]

    combined_df$qc_tier <- factor(combined_df$qc_tier, levels = qc_levels)

    ci_df <- combined_df %>%
        group_by(age_rounded, centile, qc_tier, nsamp) %>%
        summarise(lower = quantile(value, 0.025, na.rm = TRUE),
                  upper = quantile(value, 0.975, na.rm = TRUE),
                  .groups = "drop")
    mean_df <- combined_df %>%
        group_by(age_rounded, centile, qc_tier, nsamp) %>%
        summarise(value = mean(value, na.rm = TRUE), .groups = "drop")

    ci_df$nsamp   <- factor(ci_df$nsamp,   levels = nsamp_levels)
    mean_df$nsamp <- factor(mean_df$nsamp, levels = nsamp_levels)

    group_colors <- setNames(
        c("cornflowerblue", "chartreuse4", "coral1", "black")[seq_along(qc_levels)],
        qc_levels
    )
    nsamp_colors <- setNames(
        colorRampPalette(c("coral1", "#8B2F14"))(length(nsamp_levels)),
        nsamp_levels
    )

    common_ylims   <- c(max(0, min(combined_df$value, na.rm = TRUE)),
                        max(combined_df$value, na.rm = TRUE))
    common_ybreaks <- pretty(common_ylims, n = 5)
    ylims_layer    <- scale_y_continuous(limits = common_ylims, breaks = common_ybreaks,
                                         oob = scales::squish)

    make_plot_nsamp <- function(ns) {
        ci <- ci_df[  as.character(ci_df$nsamp)   == ns, ]
        mn <- mean_df[as.character(mean_df$nsamp)  == ns, ]
        ggplot() +
            geom_ribbon(data = ci,
                        aes(x = age_rounded, ymin = lower, ymax = upper,
                            linetype = centile, fill = qc_tier),
                        alpha = 0.1) +
            geom_line(data = mn,
                      aes(x = age_rounded, y = value,
                          linetype = centile, color = qc_tier),
                      linewidth = 1) +
            scale_linetype_manual(values = c("5th" = "dashed", "50th" = "solid", "95th" = "dashed")) +
            scale_color_manual(values = group_colors, name = "QC tier") +
            scale_fill_manual(values  = group_colors, name = "QC tier") +
            labs(title = if (is_first) bquote(~ n[samp] == .(ns)) else NULL) +
            theme_minimal(base_size = 16) +
            theme(legend.position = "none",
                  plot.title  = element_text(hjust = 0.5))
    }

    x_label      <- if (is_last) "Gestational Age" else ""
    x_axis_theme <- if (is_last) {
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
    } else {
        theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    }

    # one panel per nsamp level — dynamic, no hardcoded p150/p250/etc.
    nsamp_panels <- lapply(seq_along(nsamp_levels), function(j) {
        ns <- nsamp_levels[j]
        p  <- make_plot_nsamp(ns) + ylims_layer + x_axis_theme
        p  <- p + labs(y = if (j == 1) brain_features[feature] else NULL, x = x_label)
        if (j > 1) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
        p
    })

    # final panel: all nsamp at the middle QC tier
    ci_ref   <- ci_df[  ci_df$qc_tier == qc_ref, ]
    mean_ref <- mean_df[mean_df$qc_tier == qc_ref, ]

    p_ref <- ggplot() +
        geom_ribbon(data = ci_ref,
                    aes(x = age_rounded, ymin = lower, ymax = upper,
                        linetype = centile, fill = nsamp),
                    alpha = 0.1) +
        geom_line(data = mean_ref,
                  aes(x = age_rounded, y = value, linetype = centile, color = nsamp),
                  linewidth = 1) +
        scale_linetype_manual(values = c("5th" = "dashed", "50th" = "solid", "95th" = "dashed")) +
        scale_color_manual(values = nsamp_colors, name = "n") +
        scale_fill_manual(values  = nsamp_colors, name = "n") +
        labs(title = if (is_first) bquote(~ n[samp] ~ "(tier=" ~ .(qc_ref) ~ ")") else NULL) +
        theme_minimal(base_size = 16) +
        theme(legend.position = "none",
              axis.text.y = element_blank(), axis.ticks.y = element_blank(),
              plot.title  = element_text(hjust = 0.5)) +
        labs(y = NULL, x = x_label) + ylims_layer + x_axis_theme

    all_panels   <- c(nsamp_panels, list(p_ref))
    n_panels     <- length(all_panels)
    design_str   <- paste(LETTERS[seq_len(n_panels)], collapse = "")
    layout_final <- Reduce("+", all_panels) + plot_layout(design = design_str)

    plot_list[[feature]] <- layout_final
}

# ── build legend strips ────────────────────────────────────────────────────────

# QC tier legend (colors match the nsamp panels)
qc_rename_map <- c(
    "All"         = "2.0 (All)",
    "PoorPlus"    = "2.5 (PoorPlus)",
    "AcceptPlus"  = "3.0 (AcceptPlus)",
    "GroundTruth" = "3.25 (GroundTruth)"
)
qc_levels_renamed    <- qc_rename_map[qc_levels]
group_colors_renamed <- setNames(group_colors, qc_levels_renamed)

legend_qc_data <- data.frame(
    x = 1, y = 1,
    qc_tier = factor(qc_levels_renamed, levels = qc_levels_renamed)
)
p_legend_qc <- ggplot(legend_qc_data, aes(x, y, color = qc_tier, fill = qc_tier)) +
    geom_point(size = 4, shape = 15) +
    scale_color_manual(values = group_colors_renamed, name = "QC tier") +
    scale_fill_manual(values  = group_colors_renamed, name = "QC tier") +
    theme_void(base_size = 14) +
    theme(legend.position = "bottom",
          legend.direction = "horizontal",
          legend.title = element_text(face = "bold"))
leg_qc <- cowplot::get_legend(p_legend_qc)

# nsamp legend (colors match the reference panel)
legend_ns_data <- data.frame(
    x = 1, y = 1,
    nsamp = factor(nsamp_levels, levels = nsamp_levels)
)
p_legend_ns <- ggplot(legend_ns_data, aes(x, y, color = nsamp, fill = nsamp)) +
    geom_point(size = 4, shape = 15) +
    scale_color_manual(values = nsamp_colors, name = expression(n[samp])) +
    scale_fill_manual(values  = nsamp_colors, name = expression(n[samp])) +
    theme_void(base_size = 14) +
    theme(legend.position = "bottom",
          legend.direction = "horizontal",
          legend.title = element_text(face = "bold"))
leg_ns <- cowplot::get_legend(p_legend_ns)

legend_row <- cowplot::plot_grid(leg_qc, leg_ns, nrow = 1)

all_features_plot <- cowplot::plot_grid(
    wrap_plots(plot_list, ncol = 1),
    legend_row,
    ncol = 1,
    rel_heights = c(length(plot_list), 0.4)
)

ggsave(paste0(BASE, out_path), all_features_plot,
       width  = 4 * (length(nsamp_levels) + 1),
       height = 2.5 * length(plot_list) + 1, dpi = 300)
