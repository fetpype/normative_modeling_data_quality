library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)
library(scales)
library(cowplot)

# ── Configuration ─────────────────────────────────────────────────────────────
BASE <- here::here("outputs_indiv", "base_analysis")
out_path <- file.path(BASE, "main_grid.svg")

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

# Panel size (inches) — both columns share the same dimensions
PANEL_W <- 6
PANEL_H <- 4

# ── Helpers ───────────────────────────────────────────────────────────────────
make_volume_plot <- function(df, feature_label, show_x = TRUE) {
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
        scale_color_manual(values = group_colors) +
        scale_fill_manual(values  = group_colors) +
        labs(
            x = if (show_x) "Age at scan (weeks)" else NULL,
            y = bquote("Volume [" * mm^3 * "]")
        ) +
        theme_minimal(base_size = 14) +
        theme(
            legend.position = "none",
            axis.text.x     = if (show_x) element_text(angle = 45, hjust = 1) else element_blank(),
            axis.ticks.x    = if (!show_x) element_blank() else NULL,
            plot.title      = element_text(face = "bold"),
            plot.margin     = margin(t = 10, r = 10, b = 10, l = 10)
        )
}

make_e1_plot <- function(summary_df, feature_label, show_x = TRUE) {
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

    # Linear mapping norm ↔ raw so that norm_min ↔ raw_min (preserves 0 → 0 when both share sign)
    norm_min <- min(plot_df$E1_norm_CI_lower, na.rm = TRUE)
    norm_max <- max(plot_df$E1_norm_CI_upper, na.rm = TRUE)
    raw_min  <- min(plot_df$E1_CI_lower,      na.rm = TRUE)
    raw_max  <- max(plot_df$E1_CI_upper,      na.rm = TRUE)
    if (norm_max == norm_min) norm_max <- norm_min + 1e-6

    scale_factor <- raw_min / norm_min
    norm_to_raw  <- function(x) (x - norm_min) * scale_factor + raw_min
    raw_to_norm  <- function(x) (x - raw_min)  / scale_factor + norm_min

    pretty_breaks_raw  <- pretty(norm_to_raw(c(norm_min, norm_max)), n = 4)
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
        coord_cartesian(clip = "off") +
        labs(x = if (show_x) "Percentile" else NULL) +
        theme_minimal(base_size = 14) +
        theme(
            legend.position = "none",
            axis.text.x     = if (show_x) element_text(angle = 45, hjust = 1) else element_blank(),
            axis.ticks.x    = if (!show_x) element_blank() else NULL,
            plot.title      = element_text(face = "bold"),
            plot.margin     = margin(t = 10, r = 10, b = 10, l = 10)
        )
}

# ── Main loop ─────────────────────────────────────────────────────────────────
volume_plots      <- list()
e1_plots          <- list()
slope_results_all     <- list()
r2_results_all        <- list()
tail_group_results_all <- list()

for (feature in names(brain_features)) {
    feature_label <- brain_features[[feature]]
    message("Processing: ", feature)

    df <- read.csv(file.path(BASE, paste0("original_analysis_", feature, ".csv")))

    # ── E1 error per bootstrap replicate ─────────────────────────────────────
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

    # ── Tail group mean |E1_norm|: {1st,5th,10th} vs {90th,95th,99th} ────────
    tail_group_boot <- df_avg %>%
        mutate(centile_num = as.integer(gsub("[^0-9]", "", as.character(Percentile)))) %>%
        filter(centile_num %in% c(1, 5, 10, 90, 95, 99)) %>%
        mutate(tail_group = ifelse(centile_num <= 50, "lower", "upper")) %>%
        group_by(bootstrap_id, Group, tail_group) %>%
        summarise(mean_abs_E1 = mean(abs(E1_norm_mean), na.rm = TRUE), .groups = "drop")

    tail_group_feat <- tail_group_boot %>%
        group_by(Group, tail_group) %>%
        summarise(
            mean = mean(mean_abs_E1, na.rm = TRUE),
            lo   = quantile(mean_abs_E1, lower_q, na.rm = TRUE),
            hi   = quantile(mean_abs_E1, upper_q, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        mutate(Region = feature)

    tail_group_results_all[[feature]] <- tail_group_feat

    cat(sprintf("\n── Mean |E1_norm| · %s\n", feature_label))
    cat(sprintf("  %-12s  %-30s  %-30s  lower−upper\n",
                "Group", "lower {1st,5th,10th}", "upper {90th,95th,99th}"))
    cat(sprintf("  %s\n", strrep("-", 82)))
    for (g in rev(qc_order)) {
        rl <- tail_group_feat %>% filter(Group == g, tail_group == "lower")
        ru <- tail_group_feat %>% filter(Group == g, tail_group == "upper")
        if (nrow(rl) == 0 || nrow(ru) == 0) next
        cat(sprintf("  %-12s  %.4f [%.4f, %.4f]        %.4f [%.4f, %.4f]       %+.4f\n",
                    g, rl$mean, rl$lo, rl$hi, ru$mean, ru$lo, ru$hi, rl$mean - ru$mean))
    }

    # ── Centile slope fit: E1(p) = E1(50th) + β × (p − 50) ──────────────────
    # Fit per bootstrap replicate, then summarise β across replicates.
    # Three scopes: global (all centiles), lower (≤50th), upper (≥50th).
    fit_tail_slope <- function(d, tail) {
        d_fit <- switch(tail,
            global = d,
            lower  = d[d$centile_num <= 50, ],
            upper  = d[d$centile_num >= 50, ]
        )
        d_fit <- d_fit[!is.na(d_fit$E1_norm_mean), ]
        if (nrow(d_fit) < 2) {
            return(data.frame(tail = tail, intercept = NA_real_, beta = NA_real_))
        }
        d_fit$p_c <- d_fit$centile_num - 50
        if (tail == "global") {
            f         <- lm(E1_norm_mean ~ p_c, data = d_fit)
            intercept <- unname(coef(f)[1])
            beta      <- unname(coef(f)[2])
        } else {
            # Constrained: force the line through the observed E1(50th)
            e1_50 <- d$E1_norm_mean[d$centile_num == 50]
            if (length(e1_50) != 1 || is.na(e1_50)) {
                return(data.frame(tail = tail, intercept = NA_real_, beta = NA_real_))
            }
            d_fit$delta <- d_fit$E1_norm_mean - e1_50
            f         <- lm(delta ~ 0 + p_c, data = d_fit)
            intercept <- e1_50
            beta      <- unname(coef(f)[1])
        }
        data.frame(tail = tail, intercept = intercept, beta = beta)
    }

    slope_boot <- df_avg %>%
        mutate(centile_num = as.integer(gsub("[^0-9]", "", as.character(Percentile)))) %>%
        group_by(bootstrap_id, Group) %>%
        group_modify(~ bind_rows(
            fit_tail_slope(.x, "global"),
            fit_tail_slope(.x, "lower"),
            fit_tail_slope(.x, "upper")
        )) %>%
        ungroup()

    slope_feat <- slope_boot %>%
        group_by(Group, tail) %>%
        summarise(
            beta_mean      = mean(beta,      na.rm = TRUE),
            beta_lo        = quantile(beta,      lower_q, na.rm = TRUE),
            beta_hi        = quantile(beta,      upper_q, na.rm = TRUE),
            intercept_mean = mean(intercept, na.rm = TRUE),
            intercept_lo   = quantile(intercept, lower_q, na.rm = TRUE),
            intercept_hi   = quantile(intercept, upper_q, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        mutate(Region = feature)

    slope_results_all[[feature]] <- slope_feat

    cat(sprintf("\n── E1 slope β [norm] · %s\n", feature_label))
    cat(sprintf("  %-12s  %-6s  %-36s  %-36s\n",
                "Group", "Tail", "β [95% CI]", "E1(50th) intercept [95% CI]"))
    cat(sprintf("  %s\n", strrep("-", 90)))
    for (g in rev(qc_order)) {   # AcceptPlus → PoorPlus → All (GroundTruth absent: it's the reference)
        for (t in c("global", "lower", "upper")) {
            r <- slope_feat %>% filter(Group == g, tail == t)
            if (nrow(r) == 0) next
            cat(sprintf("  %-12s  %-6s  %+.5f [%+.5f, %+.5f]       %+.5f [%+.5f, %+.5f]\n",
                        g, t,
                        r$beta_mean,      r$beta_lo,      r$beta_hi,
                        r$intercept_mean, r$intercept_lo, r$intercept_hi))
        }
    }

    # ── R² on mean centile curve (averaged across bootstrap replicates) ────────
    df_mean <- df_avg %>%
        mutate(centile_num = as.integer(gsub("[^0-9]", "", as.character(Percentile)))) %>%
        group_by(Group, centile_num) %>%
        summarise(E1_norm = mean(E1_norm_mean, na.rm = TRUE), .groups = "drop") %>%
        mutate(p_c = centile_num - 50)

    # R² helpers — all use SS_tot = sum((y - mean(y))^2) so values are comparable
    r2_from_resid <- function(y, y_hat) {
        ss_res <- sum((y - y_hat)^2)
        ss_tot <- sum((y - mean(y))^2)
        if (ss_tot < 1e-12) NA_real_ else 1 - ss_res / ss_tot
    }

    r2_one_tail <- function(d_full, d_fit, tail) {
        d_fit <- d_fit[!is.na(d_fit$E1_norm), ]
        if (nrow(d_fit) < 2) return(NA_real_)
        if (tail == "global") {
            f <- lm(E1_norm ~ p_c, data = d_fit)
            return(r2_from_resid(d_fit$E1_norm, fitted(f)))
        }
        e1_50 <- d_full$E1_norm[d_full$centile_num == 50]
        if (length(e1_50) != 1 || is.na(e1_50)) return(NA_real_)
        d_fit$delta <- d_fit$E1_norm - e1_50
        beta_hat    <- coef(lm(delta ~ 0 + p_c, data = d_fit))[1]
        r2_from_resid(d_fit$E1_norm, e1_50 + beta_hat * d_fit$p_c)
    }

    # Global model (fit on all centiles) evaluated only on the lower-tail points
    r2_global_on_lower <- function(d) {
        d <- d[!is.na(d$E1_norm), ]
        if (nrow(d) < 2) return(NA_real_)
        f_global  <- lm(E1_norm ~ p_c, data = d)
        d_lower   <- d[d$centile_num <= 50, ]
        if (nrow(d_lower) < 2) return(NA_real_)
        r2_from_resid(d_lower$E1_norm, predict(f_global, newdata = d_lower))
    }

    r2_feat <- df_mean %>%
        group_by(Group) %>%
        group_modify(function(d, k) {
            data.frame(
                tail = c("global", "lower", "upper", "global_on_lower"),
                r2   = c(
                    r2_one_tail(d, d,                        "global"),
                    r2_one_tail(d, d[d$centile_num <= 50, ], "lower"),
                    r2_one_tail(d, d[d$centile_num >= 50, ], "upper"),
                    r2_global_on_lower(d)
                )
            )
        }) %>%
        ungroup() %>%
        mutate(Region = feature)

    r2_results_all[[feature]] <- r2_feat

    cat(sprintf("  R²               global  lower  upper  │  global@lower\n"))
    for (g in rev(qc_order)) {
        rv <- r2_feat %>% filter(Group == g)
        if (nrow(rv) == 0) next
        v  <- setNames(rv$r2, rv$tail)
        cat(sprintf("    %-12s      %.3f   %.3f   %.3f  │      %.3f\n",
                    g, v["global"], v["lower"], v["upper"], v["global_on_lower"]))
    }

    # Rename bootstrap vectors before summarising to avoid dplyr variable shadowing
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

    summary_df <- wilcoxon_vs_0 %>%
        left_join(wilcoxon_vs_prev, by = c("Region", "Group", "Percentile")) %>%
        mutate(
            p_raw_fdr            = p.adjust(p_raw,       method = "BH"),
            p_norm_fdr           = p.adjust(p_norm,      method = "BH"),
            p_raw_prev_fdr       = p.adjust(p_raw_prev,  method = "BH"),
            p_norm_prev_fdr      = p.adjust(p_norm_prev, method = "BH"),
            Significant_raw           = p_raw_fdr       < alpha,
            Significant_norm          = p_norm_fdr      < alpha,
            Significant_vs_prev_raw   = p_raw_prev_fdr  < alpha,
            Significant_vs_prev_norm  = p_norm_prev_fdr < alpha,
            Percentile = factor(Percentile, levels = centile_levels),
            Group      = factor(Group, levels = qc_order)
        )

    is_last <- feature == names(brain_features)[length(brain_features)]
    volume_plots[[feature]] <- make_volume_plot(df, feature_label, show_x = is_last)
    e1_plots[[feature]]     <- make_e1_plot(summary_df, feature_label, show_x = is_last)
}

# ── Assemble grid (volume | E1, one row per feature, shared centred title) ────
title_strip <- function(label) {
    ggplot() +
        labs(title = label) +
        theme_void() +
        theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14,
                                        margin = margin(b = 4)))
}

row_list <- lapply(names(brain_features), function(f) {
    title_strip(brain_features[[f]]) /
        (volume_plots[[f]] | e1_plots[[f]]) +
        plot_layout(heights = c(0.07, 1))
})

combined <- wrap_plots(row_list, ncol = 1) &
    theme(plot.background = element_rect(fill = "white", color = NA))

# ── Legend ─────────────────────────────────────────────────────────────────────
legend_qc_data <- data.frame(x = 1, y = seq_along(qc_order),
                              Group = factor(qc_order, levels = qc_order))
p_legend_qc <- ggplot(legend_qc_data, aes(x, y, color = Group, fill = Group)) +
    geom_point(size = 4, shape = 15) +
    scale_color_manual(values = group_colors, name = "QC tier") +
    scale_fill_manual(values  = group_colors, name = "QC tier") +
    theme_void(base_size = 14) +
    theme(legend.position = "bottom", legend.direction = "horizontal",
          legend.title = element_text(face = "bold"))
leg_qc <- cowplot::get_legend(p_legend_qc)

cent_df <- data.frame(
    x       = rep(c(0, 1), length(centiles_vol)),
    y       = rep(seq_along(centiles_vol), each = 2),
    centile = factor(rep(centiles_vol, each = 2), levels = centiles_vol)
)
p_legend_cent <- ggplot(cent_df, aes(x, y, linetype = centile, group = centile)) +
    geom_line() +
    scale_linetype_manual(values = c("5th" = "dashed", "50th" = "solid", "95th" = "dashed"),
                          name = "Centile") +
    theme_void(base_size = 14) +
    theme(legend.position = "bottom", legend.direction = "horizontal",
          legend.title = element_text(face = "bold"))
leg_cent <- cowplot::get_legend(p_legend_cent)

legend_row <- cowplot::plot_grid(leg_qc, leg_cent, nrow = 1)

all_features_plot <- cowplot::plot_grid(
    combined, legend_row,
    ncol = 1,
    rel_heights = c(length(brain_features), 0.4)
)

ggsave(
    filename = out_path,
    plot     = all_features_plot,
    width    = PANEL_W * 2,
    height   = PANEL_H * length(brain_features) + 0.5,
    dpi      = 300
)
message("Saved: ", out_path)

# ── Cross-region slope summary ─────────────────────────────────────────────────
slope_all <- bind_rows(slope_results_all)

slope_avg <- slope_all %>%
    group_by(Group, tail) %>%
    summarise(
        beta_mean      = mean(beta_mean,      na.rm = TRUE),
        beta_lo        = mean(beta_lo,        na.rm = TRUE),
        beta_hi        = mean(beta_hi,        na.rm = TRUE),
        intercept_mean = mean(intercept_mean, na.rm = TRUE),
        intercept_lo   = mean(intercept_lo,   na.rm = TRUE),
        intercept_hi   = mean(intercept_hi,   na.rm = TRUE),
        .groups = "drop"
    )

cat("\n\n── E1 slope β [norm] — averaged across all regions ──\n")
cat(sprintf("  %-12s  %-6s  %-36s  %-36s\n",
            "Group", "Tail", "β [95% CI]", "E1(50th) intercept [95% CI]"))
cat(sprintf("  %s\n", strrep("-", 90)))
for (g in rev(qc_order)) {
    for (t in c("global", "lower", "upper")) {
        r <- slope_avg %>% filter(Group == g, tail == t)
        if (nrow(r) == 0) next
        cat(sprintf("  %-12s  %-6s  %+.5f [%+.5f, %+.5f]       %+.5f [%+.5f, %+.5f]\n",
                    g, t,
                    r$beta_mean,      r$beta_lo,      r$beta_hi,
                    r$intercept_mean, r$intercept_lo, r$intercept_hi))
    }
}

r2_all <- bind_rows(r2_results_all)
r2_avg <- r2_all %>%
    group_by(Group, tail) %>%
    summarise(r2_mean = mean(r2, na.rm = TRUE),
              r2_min  = min(r2,  na.rm = TRUE),
              .groups = "drop")

cat("\n── R² on mean curve — averaged / worst-case across regions ──\n")
cat(sprintf("  %-12s  %-15s  mean R²   min R²\n", "Group", "Tail"))
cat(sprintf("  %s\n", strrep("-", 50)))
for (g in rev(qc_order)) {
    for (t in c("global", "lower", "upper", "global_on_lower")) {
        r <- r2_avg %>% filter(Group == g, tail == t)
        if (nrow(r) == 0) next
        cat(sprintf("  %-12s  %-15s    %.3f      %.3f\n", g, t, r$r2_mean, r$r2_min))
    }
}

tail_group_all <- bind_rows(tail_group_results_all)

tail_group_avg <- tail_group_all %>%
    group_by(Group, tail_group) %>%
    summarise(
        mean = mean(mean, na.rm = TRUE),
        lo   = mean(lo,   na.rm = TRUE),
        hi   = mean(hi,   na.rm = TRUE),
        .groups = "drop"
    )

cat("\n── Mean |E1_norm| tail groups — averaged across regions ──\n")
cat(sprintf("  %-12s  %-30s  %-30s  lower−upper\n",
            "Group", "lower {1st,5th,10th}", "upper {90th,95th,99th}"))
cat(sprintf("  %s\n", strrep("-", 82)))
for (g in rev(qc_order)) {
    rl <- tail_group_avg %>% filter(Group == g, tail_group == "lower")
    ru <- tail_group_avg %>% filter(Group == g, tail_group == "upper")
    if (nrow(rl) == 0 || nrow(ru) == 0) next
    cat(sprintf("  %-12s  %.4f [%.4f, %.4f]        %.4f [%.4f, %.4f]       %+.4f\n",
                g, rl$mean, rl$lo, rl$hi, ru$mean, ru$lo, ru$hi, rl$mean - ru$mean))
}

cat("\n── β asymmetry (upper − lower), normalized, averaged across regions ──\n")
cat("  Positive = upper tail steeper than lower\n")
slope_asym <- slope_all %>%
    filter(tail %in% c("lower", "upper")) %>%
    select(Group, Region, tail, beta_mean) %>%
    pivot_wider(names_from = tail, values_from = beta_mean) %>%
    mutate(asymmetry = upper - lower) %>%
    group_by(Group) %>%
    summarise(asym_mean = mean(asymmetry, na.rm = TRUE), .groups = "drop")
for (g in rev(qc_order)) {
    r <- slope_asym %>% filter(Group == g)
    if (nrow(r) == 0) next
    cat(sprintf("  %-12s  Δβ = %+.5f\n", g, r$asym_mean))
}
