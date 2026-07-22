library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(scales)

# ── Configuration ─────────────────────────────────────────────────────────────
BASE <- here::here("outputs_indiv", "base_analysis")
BASE_GT <- here::here("outputs_indiv", "base_analysis_fixed_harmo")


brain_features <- c(
    "eCSF_Ventricles_total"     = "eCSF Volume",
    "cGrey_Matter_Volume"       = "Cortical Gray Matter Volume",
    "White_Matter_Volume"       = "White Matter Volume",
    "Lateral_Ventricles_Volume" = "Lateral Ventricles Volume",
    "Cerebellum_Volume"         = "Cerebellum Volume"
    "Basal_Ganglia_Volume"      = "Basal Ganglia Volume",
    "Brainstem_Volume"          = "Brainstem Volume",
    "Thalamus_Volume"           = "Thalamus Volume"
)
out_path <- file.path(BASE_GT, "comparison_grid_all.svg")

group_colors <- c(
    "GroundTruth" = "black",
    "AcceptPlus"  = "coral1",
    "PoorPlus"    = "chartreuse4",
    "All"         = "cornflowerblue"
)
qc_order       <- c("GroundTruth", "AcceptPlus", "PoorPlus", "All")
centile_levels <- c("1st", "5th", "10th", "50th", "90th", "95th", "99th")
centiles_vol   <- c("5th", "50th", "95th")
alpha          <- 0.05
CONFIDENCE_LEVEL <- 0.95
lower_q        <- (1 - CONFIDENCE_LEVEL) / 2
upper_q        <- 1 - lower_q

PANEL_W <- 4
PANEL_H <- 3

# ── Helpers ───────────────────────────────────────────────────────────────────
make_volume_plot <- function(df, feature_label) {
    df_vol <- df %>% filter(centile %in% centiles_vol)

    ci_df <- df_vol %>%
        group_by(age_rounded, qc, centile) %>%
        summarise(
            lower = quantile(value, 0.025, na.rm = TRUE),
            upper = quantile(value, 0.975, na.rm = TRUE),
            .groups = "drop"
        )
    mean_df <- df_vol %>%
        group_by(age_rounded, qc, centile) %>%
        summarise(value = mean(value, na.rm = TRUE), .groups = "drop")

    ggplot() +
        geom_ribbon(
            data = ci_df,
            aes(x = age_rounded, ymin = lower, ymax = upper, linetype = centile, fill = qc),
            alpha = 0.1
        ) +
        geom_line(
            data = mean_df,
            aes(x = age_rounded, y = value, linetype = centile, color = qc),
            linewidth = 1
        ) +
        scale_linetype_manual(values = c("5th" = "dashed", "50th" = "solid", "95th" = "dashed")) +
        scale_color_manual(
            values     = group_colors,
            aesthetics = c("colour", "fill"),
            name       = "QC Group"
        ) +
        guides(linetype = "none", colour = "none", fill = "none") +
        labs(
            x = "Age at scan (weeks)",
            y = bquote("Volume [" * mm^3 * "]")
        ) +
        theme_minimal(base_size = 14) +
        theme(
            legend.position = "none",
            axis.text.x = element_text(angle = 45, hjust = 1),
            plot.title  = element_text(face = "bold"),
            plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
        )
}

# forced_ylim: numeric(2) c(min, max) in normalised E1 units; when provided the
# primary y-axis is locked to this range so the two E1 panels are comparable.
make_e1_plot <- function(summary_df, feature_label, forced_ylim = NULL) {
    dodge_w    <- 0.9
    pad_global <- max(abs(summary_df$E1_norm_CI_upper - summary_df$E1_norm_CI_lower), na.rm = TRUE) * 0.1

    plot_df <- summary_df %>%
        mutate(
            sig0       = Significant_norm,
            sigprev    = coalesce(Significant_vs_prev_norm, FALSE),
            star_n     = as.integer(sig0) + as.integer(sigprev),
            SigMark    = if_else(star_n > 0, strrep("*", star_n), ""),
            .pad       = pad_global * 0.1,
            label_y    = if_else(E1_norm_CI_lower <= 0,
                                 E1_norm_CI_lower - .pad,
                                 E1_norm_CI_upper + .pad),
            vjust_star = if_else(label_y < 0, 1.2, 0.0)
        )

    norm_min <- min(plot_df$E1_norm_CI_lower, na.rm = TRUE)
    norm_max <- max(plot_df$E1_norm_CI_upper, na.rm = TRUE)
    raw_min  <- min(plot_df$E1_CI_lower,      na.rm = TRUE)
    raw_max  <- max(plot_df$E1_CI_upper,      na.rm = TRUE)
    if (norm_max == norm_min) norm_max <- norm_min + 1e-6

    scale_factor <- raw_min / norm_min
    norm_to_raw  <- function(x) (x - norm_min) * scale_factor + raw_min
    raw_to_norm  <- function(x) (x - raw_min)  / scale_factor + norm_min

    # Secondary axis breaks span the displayed norm range so grid lines stay in view
    display_range      <- if (!is.null(forced_ylim)) forced_ylim else c(norm_min, norm_max)
    pretty_breaks_raw  <- pretty(norm_to_raw(display_range), n = 4)
    sec_grid_positions <- raw_to_norm(pretty_breaks_raw)

    ggplot(plot_df, aes(x = Percentile, y = E1_norm_mean, fill = Group)) +
        geom_hline(yintercept = sec_grid_positions,
                   linetype = "dotted", color = "grey60", linewidth = 0.3) +
        geom_hline(yintercept = 0, linetype = "dashed") +
        geom_bar(stat = "identity", position = position_dodge(width = dodge_w)) +
        geom_errorbar(
            aes(ymin = E1_norm_CI_lower, ymax = E1_norm_CI_upper),
            position = position_dodge(width = dodge_w),
            width = 0.2, color = "black"
        ) +
        geom_text(
            aes(y = label_y, label = SigMark, vjust = vjust_star),
            position = position_dodge(width = dodge_w),
            size = 5, na.rm = TRUE
        ) +
        scale_fill_manual(values = group_colors) +
        scale_y_continuous(
            name     = "Normalized E1 Error",
            sec.axis = sec_axis(
                transform = norm_to_raw,
                name      = "Raw E1 Error",
                breaks    = pretty_breaks_raw,
                labels    = comma
            )
        ) +
        coord_cartesian(clip = "off", ylim = forced_ylim) +
        labs(x = "Percentile") +
        theme_minimal(base_size = 14) +
        theme(
            legend.position = "none",
            axis.text.x     = element_text(angle = 45, hjust = 1),
            plot.title      = element_text(face = "bold"),
            plot.margin     = margin(t = 10, r = 10, b = 10, l = 10)
        )
}

compute_summary_df <- function(df) {
    df_E1 <- df %>%
        pivot_wider(names_from = qc, values_from = value) %>%
        pivot_longer(
            cols     = -c(bootstrap_id, age_at_scan, age_rounded, Region, centile, GroundTruth),
            names_to = "qc", values_to = "value"
        ) %>%
        mutate(E1 = value - GroundTruth, GT = GroundTruth)

    df_avg <- df_E1 %>%
        rename(Percentile = centile, Group = qc) %>%
        mutate(
            Percentile = factor(Percentile, levels = centile_levels),
            Group      = factor(Group, levels = qc_order)
        ) %>%
        group_by(Region, bootstrap_id, Group, Percentile) %>%
        summarise(
            E1_mean = mean(E1, na.rm = TRUE),
            GT      = mean(GT, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        mutate(E1_norm_mean = E1_mean / GT)

    wilcoxon_vs_0 <- df_avg %>%
        rename(E1_vec = E1_mean, E1_norm_vec = E1_norm_mean) %>%
        group_by(Region, Group, Percentile) %>%
        summarise(
            E1_mean          = mean(E1_vec,      na.rm = TRUE),
            E1_CI_lower      = quantile(E1_vec,      probs = lower_q, na.rm = TRUE),
            E1_CI_upper      = quantile(E1_vec,      probs = upper_q, na.rm = TRUE),
            p_raw            = wilcox.test(E1_vec,      mu = 0)$p.value,
            E1_norm_mean     = mean(E1_norm_vec, na.rm = TRUE),
            E1_norm_CI_lower = quantile(E1_norm_vec, probs = lower_q, na.rm = TRUE),
            E1_norm_CI_upper = quantile(E1_norm_vec, probs = upper_q, na.rm = TRUE),
            p_norm           = wilcox.test(E1_norm_vec, mu = 0)$p.value,
            .groups          = "drop"
        )

    wilcoxon_vs_prev <- df_avg %>%
        mutate(Group = factor(Group, levels = qc_order)) %>%
        arrange(Region, Percentile, bootstrap_id, Group) %>%
        group_by(Region, Percentile, bootstrap_id) %>%
        mutate(
            prev_E1      = lag(E1_mean),
            prev_E1_norm = lag(E1_norm_mean)
        ) %>%
        ungroup() %>%
        group_by(Region, Group, Percentile) %>%
        reframe(
            diff_raw  = E1_mean      - prev_E1,
            diff_norm = E1_norm_mean - prev_E1_norm
        ) %>%
        group_by(Region, Group, Percentile) %>%
        summarise(
            p_raw_prev  = tryCatch(wilcox.test(diff_raw,  mu = 0)$p.value, error = function(e) NA_real_),
            p_norm_prev = tryCatch(wilcox.test(diff_norm, mu = 0)$p.value, error = function(e) NA_real_),
            .groups = "drop"
        )

    wilcoxon_vs_0 %>%
        left_join(wilcoxon_vs_prev, by = c("Region", "Group", "Percentile")) %>%
        mutate(
            p_raw_fdr           = p.adjust(p_raw,       method = "BH"),
            p_norm_fdr          = p.adjust(p_norm,      method = "BH"),
            p_raw_prev_fdr      = p.adjust(p_raw_prev,  method = "BH"),
            p_norm_prev_fdr     = p.adjust(p_norm_prev, method = "BH"),
            Significant_raw          = p_raw_fdr      < alpha,
            Significant_norm         = p_norm_fdr     < alpha,
            Significant_vs_prev_raw  = p_raw_prev_fdr < alpha,
            Significant_vs_prev_norm = p_norm_prev_fdr < alpha,
            Percentile = factor(Percentile, levels = centile_levels),
            Group      = factor(Group, levels = qc_order)
        )
}

# ── Main loop ─────────────────────────────────────────────────────────────────
volume_plots_base <- list()
e1_plots_base     <- list()
volume_plots_gt   <- list()
e1_plots_gt       <- list()

for (feature in names(brain_features)) {
    feature_label <- brain_features[[feature]]
    message("Processing: ", feature)

    df_base      <- read.csv(file.path(BASE,    paste0("original_analysis_", feature, ".csv")))
    summary_base <- compute_summary_df(df_base)

    df_gt      <- read.csv(file.path(BASE_GT, paste0("original_analysis_", feature, ".csv")))
    summary_gt <- compute_summary_df(df_gt)

    shared_ylim <- c(
        min(summary_base$E1_norm_CI_lower, summary_gt$E1_norm_CI_lower, na.rm = TRUE),
        max(summary_base$E1_norm_CI_upper, summary_gt$E1_norm_CI_upper, na.rm = TRUE)
    )

    volume_plots_base[[feature]] <- make_volume_plot(df_base, feature_label)
    e1_plots_base[[feature]]     <- make_e1_plot(summary_base, feature_label, forced_ylim = shared_ylim)
    volume_plots_gt[[feature]]   <- make_volume_plot(df_gt,    feature_label)
    e1_plots_gt[[feature]]       <- make_e1_plot(summary_gt,   feature_label, forced_ylim = shared_ylim)
}

# ── Shared legend ─────────────────────────────────────────────────────────────
legend_labels <- c("GroundTruth" = "GroundTruth", "AcceptPlus" = "AcceptPlus", "PoorPlus" = "PoorPlus", "All" = "All")

legend_source <- ggplot(
    data.frame(Group = factor(qc_order, levels = qc_order)),
    aes(
        xmin = as.integer(Group) - 0.4, xmax = as.integer(Group) + 0.4,
        ymin = 0, ymax = 1, fill = Group
    )
) +
    geom_rect() +
    scale_fill_manual(values = group_colors, labels = legend_labels, name = NULL) +
    guides(fill = guide_legend(nrow = 1)) +
    theme_void() +
    theme(legend.position = "bottom", legend.direction = "horizontal")

g_legend  <- ggplotGrob(legend_source)
leg_idx   <- which(g_legend$layout$name %in% c("guide-box", "guide-box-bottom", "guide-box-inside"))
legend_panel <- wrap_elements(g_legend$grobs[[leg_idx[1]]])

# ── Assemble grid ─────────────────────────────────────────────────────────────
# Layout per row: title / (vol_base | e1_base | vol_gt | e1_gt)
title_strip <- function(label) {
    ggplot() +
        labs(title = label) +
        theme_void() +
        theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14,
                                        margin = margin(b = 4)))
}

row_list <- lapply(names(brain_features), function(f) {
    title_strip(brain_features[[f]]) /
        (volume_plots_base[[f]] | e1_plots_base[[f]] | volume_plots_gt[[f]] | e1_plots_gt[[f]]) +
        plot_layout(heights = c(0.07, 1))
})

combined <- wrap_plots(
        c(row_list, list(legend_panel)),
        ncol    = 1,
        heights = c(rep(1, length(row_list)), 0.15)
    ) &
    theme(plot.background = element_rect(fill = "white", color = NA))

ggsave(
    filename = out_path,
    plot     = combined,
    width    = PANEL_W * 4,
    height   = PANEL_H * length(brain_features),
    dpi      = 300
)
message("Saved: ", out_path)
