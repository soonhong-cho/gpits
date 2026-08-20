## =============================================================================
##  03_heller_diagnostics.R
##  Additional analyses and diagnostics for the Heller application
##  (Supplementary Material E and F)
## =============================================================================
# library
suppressPackageStartupMessages({
  library(gpss)
  library(tidyverse)
  library(grid)
  library(gridExtra)
  library(lubridate)
  library(sandwich)
  library(lmtest)
})
source("code/00_its_helpers.R")
fig_w_full <- 159   # mm

## data and upstream fits
heller <- readRDS("results/df_heller.rds")
df_heller <- heller$df_heller
treat_date <- heller$treat_date
df_national <- readRDS("results/df_national.rds")
dc_wa <- readRDS("results/res_dc_wa.rds")
res_dc <- dc_wa$res_dc
df_dc <- dc_wa$df_dc
panel_res_heller <- readRDS("results/panel_res_heller.rds")
agg_heller <- readRDS("results/agg_heller.rds")
unit_names <- names(panel_res_heller)
n_units <- length(unit_names)

## Additional analyses of Heller
# 1. Placebo checks
actual_treatment <- treat_date
seg_linear <- run_segmented_placebo(df_national, actual_treatment, "national_mean",
                                    polynomial = "linear", time_factor = "month")
seg_quadratic <- run_segmented_placebo(df_national, actual_treatment, "national_mean",
                                       polynomial = "quadratic", time_factor = "month")
seg_cubic <- run_segmented_placebo(df_national, actual_treatment, "national_mean",
                                   polynomial = "cubic", time_factor = "month")

## Combine results
# GP ITS placebo
panel_res_heller_placebo12 <- fit_panel_gp_its(
  df = df_heller,
  unit_col = "state_abb",
  y_col = "handgun_rate",
  date_col = "date",
  date_treat = treat_date,
  covariate_cols = "month",
  cat_columns = "month",
  kernel_type = "gaussian_periodic_linear",
  interval_type = "prediction",
  period = 12,
  placebo_check = TRUE,
  placebo_periods = 12,
  verbose = FALSE
)
saveRDS(panel_res_heller_placebo12, "results/panel_res_heller_placebo12.rds")

agg_heller_placebo12 <- aggregate_gp_its(
  gp_its_list = panel_res_heller_placebo12,
  unit_names = names(panel_res_heller_placebo12),
  verbose = FALSE
)
saveRDS(agg_heller_placebo12, "results/agg_heller_placebo12.rds")

all_results <- bind_rows(
  seg_linear %>% mutate(method = "Segmented Linear"),
  seg_quadratic %>% mutate(method = "Segmented Quadratic"),
  seg_cubic %>% mutate(method = "Segmented Cubic")
) %>%
  mutate(time_since_treat = as.numeric(interval(actual_treatment, date) %/% months(1))) %>%
  dplyr::select(-date)

all_results <- bind_rows(all_results,
                         agg_heller_placebo12$placebo_ATE_s %>%
                           rename(time_since_treat = time, estimate = tau_t, se = tau_t_se,
                                  lwr = tau_t_lwr, upr = tau_t_upr) %>%
                           mutate(method = "GP", sig = abs(estimate/se) > 1.96) %>%
                           dplyr::select(-period) %>%
                           dplyr::select(names(all_results))) %>%
  mutate(method = factor(method, levels = c("Segmented Linear", "Segmented Quadratic",
                                            "Segmented Cubic", "GP")))
# Coverage counts quoted in Section 6 and Supplementary Material E.1
all_results %>% group_by(method) %>% reframe(sig = 12-sum(sig)) %>% print()

heller_placebo_comparison <- ggplot(all_results, aes(x = time_since_treat)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "#4671D5", alpha = 0.3) +
  geom_line(aes(y = estimate), color = "black", linewidth = 0.6) +
  geom_point(aes(y = estimate, color = sig)) +
  facet_wrap(~ method, ncol = 2) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red"),
                     labels = c("Interval Contains Zero", "Not"),
                     name = "") +
  scale_x_continuous(breaks=seq(-12, 0, 2)) +
  labs(title = "", x = "Time Since Treatment", y = "Estimate") +
  theme_bw() +
  theme(strip.text = element_text(face = "bold", size = 10),
        plot.title = element_text(hjust = 0.5),
        legend.position = "bottom",
        panel.spacing = unit(1, "lines"))
ggsave("figures/FigureE2_heller_placebo_comparison.pdf", heller_placebo_comparison,
       width = fig_w_full, height = fig_w_full*(4/5), units = "mm",
       device = cairo_pdf, bg = "white")

## 2. Cumulative effect plot
heller_by_time_cum <-
  aggregate_plots(agg_heller$ATE_s, agg_heller$ATE_i, n_units,
                  placebo_ATE_s = agg_heller$placebo_ATE_s)$cumulative +
  labs(y="", x="Months Since Heller Decision", title = "") +
  lims(y=c(-100, 100)) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5))
ggsave("figures/FigureE4_heller_cumulative.pdf", heller_by_time_cum,
       width = fig_w_full, height = fig_w_full*(3/4), units = "mm",
       device = cairo_pdf, bg = "white")

## 3. Residual visualization
# Fit GP to entire period and extract residuals
w <- 2
h <- 10
all_residuals_full <- list()
for(state in names(panel_res_heller)) {
  y_all <- panel_res_heller[[state]]$y
  dates_all <- panel_res_heller[[state]]$dates
  X_all <- data.frame(time = seq_along(y_all),
                      month = as.factor(format(dates_all, "%m")))

  gp_full <- gp_train(X = X_all, Y = y_all, b = NULL, s2 = NULL, optimize = TRUE,
                      scale = TRUE, kernel_type = "gaussian_periodic_linear", period = 12,
                      mixed_data = TRUE,
                      cat_columns = "month")

  # Get fitted values for entire period, get residuals
  gp_pred_full <- gp_predict(gp_full, X_all)
  y_fitted_all <- gp_pred_full$Ys_mean_orig
  residuals_all <- y_all - y_fitted_all

  all_residuals_full[[state]] <- data.frame(
    state = state,
    date = dates_all,
    residual = residuals_all,
    period = ifelse(dates_all < panel_res_heller[[state]]$date_treat, "Pre", "Post")
  )
}
residuals_full_df <- do.call(rbind, all_residuals_full)
## Largest residual: Louisiana, September 2005 (Hurricane Katrina)
residuals_full_df[which.max(residuals_full_df$residual),] %>% print()
heller_residuals <- ggplot(residuals_full_df %>% filter(date>=as.Date("2001-11-01")),
       aes(x = date , y = residual, col = period)) +
  geom_point(alpha = 0.4, position = position_jitter(width = w, height = h)) +
  scale_color_manual(values = c("blue", "black")) +
  geom_vline(xintercept = panel_res_heller[[1]]$date_treat,
             linetype = "dashed", color = "black") +
  geom_hline(yintercept = 0, linetype = "solid", color = "gray50") +
  labs(x = "", y = "Residuals", title = "", color = "") +
  theme_bw() + theme(legend.position = "none")
ggsave("figures/FigureE5_heller_residuals.pdf", heller_residuals,
       width = fig_w_full, height = fig_w_full*(3/4), units = "mm",
       device = cairo_pdf, bg = "white")

## 4. A pseudo-placebo outcome: long gun rate
# Fit
panel_res_heller_longgun <- fit_panel_gp_its(
  df = df_heller,
  unit_col = "state_abb",
  y_col = "longgun_rate",
  date_col = "date",
  date_treat = treat_date,
  covariate_cols = "month",
  cat_columns = "month",
  kernel_type = "gaussian_periodic_linear",
  interval_type = "prediction",
  period = 12,
  placebo_check = TRUE,
  verbose = FALSE
)
saveRDS(panel_res_heller_longgun, "results/panel_res_heller_longgun.rds")

agg_heller_longgun <- aggregate_gp_its(
  gp_its_list = panel_res_heller_longgun,
  unit_names = names(panel_res_heller_longgun),
  verbose = FALSE
)
saveRDS(agg_heller_longgun, "results/agg_heller_longgun.rds")

heller_by_time_longgun <-
  aggregate_plots(agg_heller_longgun$ATE_s, agg_heller_longgun$ATE_i, n_units,
                  placebo_ATE_s = agg_heller_longgun$placebo_ATE_s)$pointwise$data %>%
  ggplot(aes(x=time, y=effect)) +
  geom_hline(yintercept=0, linetype="dashed") +
  geom_vline(xintercept=0, linetype="dashed") +
  geom_ribbon(aes(x = time, ymin=lwr, ymax=upr), fill="lightgrey", alpha=0.5) +
  geom_ribbon(data = .%>% filter(time < 1),
              aes(ymin = lwr, ymax = upr),
              fill = "#4671D5", alpha = 0.3) +
  geom_line() + geom_point() +
  lims(y=c(-100, 150)) +
  labs(y="", x="Months Since Heller Decision",
       ## [migration] typo "Ttime" -> "Time" in the panel title
       title = expression("Effect on Long Guns, by Time")) +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(hjust = 0.5))

# Plot by state
heller_by_states_longgun <-
  agg_heller_longgun$ATE_i %>%
  mutate(unit = factor(unit, levels = unit[order(effect)])) %>%
  ggplot(aes(x = unit, y = effect)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey") +
  geom_errorbar(aes(ymin = lwr, ymax = upr), width = 0.1, linewidth = 0.4) +
  geom_point(size = 1) +
  coord_flip() +
  labs(x = "", y = "Average Monthly Effect",
       title = expression("Effect on Long Guns, by State")) +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(size = rel(0.55)),
        plot.title = element_text(hjust = 0.5))

# Plot by state
heller_by_states_longgun_cum <-
  data.frame(
    unit = colnames(agg_heller_longgun$matrices$tau_cum),
    effect_cum = agg_heller_longgun$matrices$tau_cum[nrow(agg_heller_longgun$matrices$tau_cum), ],
    se_cum = agg_heller_longgun$matrices$se_cum[nrow(agg_heller_longgun$matrices$se_cum), ],
    # Get pre-treatment SDs
    pre_tx_sd = sapply(panel_res_heller_longgun[names(panel_res_heller_longgun)],
                       function(m) m$gp_model$Y.init.sd)
  ) %>%
  mutate(
    lwr_cum = effect_cum - 1.96 * se_cum,
    upr_cum = effect_cum + 1.96 * se_cum,
    # Standardize everything
    effect_sd = effect_cum / pre_tx_sd,
    lwr_sd = lwr_cum / pre_tx_sd,
    upr_sd = upr_cum / pre_tx_sd
  ) %>%
  mutate(unit = factor(unit, levels = unit[order(effect_sd)]))

## Number quoted in Section 6: standardized cumulative long-gun effect for D.C.
heller_by_states_longgun_cum %>% filter(unit == "DC") %>%
  select(effect_sd, lwr_sd, upr_sd) %>% print()

heller_by_state_longgun_plot <- heller_by_states_longgun_cum %>%
  ggplot(aes(x = unit, y = effect_sd)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey") +
  geom_errorbar(aes(ymin = lwr_sd, ymax = upr_sd, color = (unit == "DC")),
                width = 0.1, linewidth = 0.4, show.legend = FALSE) +
  geom_point(aes(color = (unit == "DC")), size = 1, show.legend = FALSE) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "black")) +
  coord_flip() +
  labs(x = "", y = "(Standardized) Cumulative Effect",
       title = "Cumulative Effect (Standardized)") +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(size = rel(0.55)),
        plot.title = element_text(hjust = 0.5))

p_longgun <- arrangeGrob(heller_by_state_longgun_plot, heller_by_time_longgun,
                         respect=TRUE, ncol=2)
ggsave("figures/FigureE6_heller_atts_longgun.pdf", p_longgun,
       width = fig_w_full, height = fig_w_full / 2, units = "mm",
       device = cairo_pdf, bg = "white")

## 5. Bandwidth Sensitivity Analysis for GP-ITS
sense_with_b <- function(df, b_value, date_treat, kernel_type = "gaussian_periodic_linear",
                                period = 12, verbose = FALSE) {

  message(sprintf("\n=== Running analysis with b = %g ===", b_value))
  states <- unique(df$state_abb)
  n_states <- length(states)

  state_results <- list()
  if (!verbose) {pb <- txtProgressBar(min = 0, max = n_states, style = 3)} # Progress bar

  # Fit GP-ITS for each state with specified b
  for (i in seq_along(states)) {
    if (!verbose) setTxtProgressBar(pb, i)
    state_data <- df %>% filter(state_abb == states[i])
    month_df <- data.frame(month = as.factor(state_data$month))

    tryCatch({
      res <- gp_its(
        y = state_data$handgun_rate,
        dates = state_data$date,
        date_treat = date_treat,
        covariates = month_df,
        mixed_data = TRUE,
        cat_columns = "month",
        kernel_type = kernel_type,
        b = b_value,  # Use specified b value
        period = period,
        scale = TRUE,
        optimize = TRUE,  # Still optimize s2
        interval_type = "prediction",
        alpha = 0.05,
        placebo_check = FALSE,  # Skip for speed
        verbose = FALSE
      )
      state_results[[states[i]]] <- res
    }, error = function(e) {
      if (verbose) cat(sprintf("\nFailed for %s with b=%g: %s\n", states[i], b_value, e$message))
      state_results[[states[i]]] <- NULL
    })
  }
  if (!verbose) close(pb)

  # Aggregate results
  agg_results <- aggregate_gp_its(gp_its_list = state_results,
                                  unit_names = names(state_results), verbose = FALSE)
  return(list(b_value = b_value,
              state_results = state_results,
              aggregate = agg_results))
}

b_original_of <- function(res) res$gp_model$b * mean(res$gp_model$X.init.sd^2)

# b_values (original and scaled b values)
b_optimal <- round(b_original_of(panel_res_heller[[1]]), 3)   # ~94.731 on the Heller design
b_values_original <- c(1, 5, 10, 50, b_optimal, 100, 150) # Define b values to test (original scale, label)
optimal_index <- which(b_values_original == b_optimal)   # was: == 94.731 (hard-coded)
b_values <- b_values_original / mean(panel_res_heller[[1]]$gp_model$X.init.sd^2) # scaled, value
b_labels_modified <- as.character(b_values_original)
b_labels_modified[optimal_index] <- paste0(b_optimal, " (optimal)")

all_results <- list()
for (b in b_values) {
  all_results[[as.character(b)]] <- sense_with_b(
    df = df_heller,
    b_value = b,
    date_treat = treat_date,
    kernel_type = "gaussian_periodic_linear",
    period = 12,
    verbose = FALSE
  )
}

# National average monthly effects (ATE_s)
extract_national_effects <- function(results_list) {
  map_df(names(results_list), function(b_cand) {
    b_val <- as.numeric(b_cand)
    ate_s <- results_list[[b_cand]]$aggregate$ATE_s
    ate_s %>% mutate(b = b_val)
  })
}
national_effects_df <- extract_national_effects(all_results)

# For plots
national_effects_df <- national_effects_df %>%
  mutate(b_factor = factor(b, levels = b_values, labels = b_labels_modified))
factor_levels <- levels(national_effects_df$b_factor)
colors_vector <- setNames(scales::hue_pal()(length(factor_levels)), factor_levels)
colors_vector[which(grepl("optimal", factor_levels))] <- "black"
linetype_vector <- setNames(rep("dashed", length(factor_levels)), factor_levels)
linetype_vector[which(grepl("optimal", factor_levels))] <- "solid"
linewidth_vector <- setNames(rep(0.5, length(factor_levels)), factor_levels)
linewidth_vector[which(grepl("optimal", factor_levels))] <- 0.6

# National Average Monthly Effects by b
sens_b_national <- national_effects_df %>%
  ggplot(aes(x = time-1, y = tau_t)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(aes(color = b_factor, linetype = b_factor, linewidth = b_factor, group = b_factor)) +
  scale_color_manual(name = "b value (original scale)", values = colors_vector) +
  scale_linetype_manual(name = "b value (original scale)", values = linetype_vector) +
  scale_linewidth_manual(name = "b value (original scale)", values = linewidth_vector) +
  lims(y=c(-10, 50)) +
  labs(x = "Months Since Treatment",
       y = "Effect Estimates",
       title = "National Average Effects by b values") +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(nrow = 1))

# DC only
b_optimal_dc <- round(b_original_of(res_dc), 3)   # [migration fix, bug #1]
b_values_original_dc <- c(1, 5, 10, 50, b_optimal_dc, 100, 150) # Original scale
dc_scaling_factor <- mean(res_dc$gp_model$X.init.sd^2)
b_values_scaled <- b_values_original_dc / dc_scaling_factor # Scaled values to pass to the function
b_labels <- as.character(b_values_original_dc)
b_labels[b_values_original_dc == b_optimal_dc] <- paste0(b_optimal_dc, " (optimal)")
dc_sense_results <- list()
for (i in seq_along(b_values_scaled)) {

  b_scaled <- b_values_scaled[i]
  b_orig_label <- as.character(b_values_original_dc[i])
  dc_sense_results[[b_orig_label]] <- sense_with_b(
    df = df_dc,
    b_value = b_scaled,
    date_treat = treat_date,
    kernel_type = "gaussian_periodic_linear",
    period = 12,
    verbose = FALSE
  )
}
dc_effects_df <- map_df(names(dc_sense_results), function(b_label) {
  # The 'aggregate$ATE_s' will just be D.C.'s ATE_s since it's the only unit
  ate_s_data <- dc_sense_results[[b_label]]$aggregate$ATE_s
  ate_s_data %>% mutate(b_original = b_label)
})
dc_effects_df <- dc_effects_df %>%
  mutate(b_factor = factor(b_original,
                           levels = as.character(b_values_original_dc),
                           labels = b_labels))
factor_levels_dc <- levels(dc_effects_df$b_factor)
colors_vector_dc <- setNames(scales::hue_pal()(length(factor_levels_dc)), factor_levels_dc)
colors_vector_dc[which(grepl("optimal", factor_levels_dc))] <- "black"
linetype_vector_dc <- setNames(rep("dashed", length(factor_levels_dc)), factor_levels_dc)
linetype_vector_dc[which(grepl("optimal", factor_levels_dc))] <- "solid"
linewidth_vector_dc <- setNames(rep(0.5, length(factor_levels_dc)), factor_levels_dc)
linewidth_vector_dc[which(grepl("optimal", factor_levels_dc))] <- 0.6

sens_b_dc <- dc_effects_df %>%
  ggplot(aes(x = time - 1, y = tau_t)) + # time-1 to make 0 the first post-period
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_line(aes(color = b_factor, linetype = b_factor, linewidth = b_factor, group = b_factor)) +
  scale_color_manual(name = "b value (original scale)", values = colors_vector_dc) +
  scale_linetype_manual(name = "b value (original scale)", values = linetype_vector_dc) +
  scale_linewidth_manual(name = "b value (original scale)", values = linewidth_vector_dc) +
  labs(x = "Months Since Treatment",
       y = "Effect Estimates",
       title = "D.C. Monthly Effects by b value") +
  lims(y=c(-1, 10)) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(nrow = 1))

g_legend <- function(a.gplot){
  tmp <- ggplot_gtable(ggplot_build(a.gplot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  legend <- tmp$grobs[[leg]]
  return(legend)
}
the_legend <- g_legend(sens_b_national) # Extract the legend from the national plot
sens_b_combined <- arrangeGrob(
  arrangeGrob(
    sens_b_dc + theme(legend.position = "none"),
    sens_b_national + theme(legend.position = "none"),
    ncol = 2
  ),
  the_legend,
  nrow = 2,
  heights = c(10, 1)
)
ggsave("figures/FigureF1_sense_b_combined.pdf", sens_b_combined,
       width = fig_w_full, height = fig_w_full / 2, units = "mm",
       device = cairo_pdf, bg = "white")


## State-specific Average Effects Distribution by b
extract_state_effects <- function(results_list, panel_res_heller) {
  map_df(names(results_list), function(b_cand) {
    b_val <- as.numeric(b_cand)

    # Extract cumulative matrices
    tau_cum_matrix <- results_list[[b_cand]]$aggregate$matrices$tau_cum
    se_cum_matrix <- results_list[[b_cand]]$aggregate$matrices$se_cum
    unit_names <- colnames(tau_cum_matrix)

    # Get pre-treatment SDs from the *original* optimal run
    pre_tx_sd <- sapply(panel_res_heller[unit_names], function(m) m$gp_model$Y.init.sd)

    # Get the final cumulative effect (last row) and standardize
    data.frame(
      unit = unit_names,
      effect_cum = tau_cum_matrix[nrow(tau_cum_matrix), ],
      se_cum = se_cum_matrix[nrow(se_cum_matrix), ],
      pre_tx_sd = pre_tx_sd
    ) %>%
      mutate(effect_sd = effect_cum / pre_tx_sd, b = b_val)
  })
}

# Pass the original 'panel_res_heller' to get the SDs for standardization
state_effects_df <- extract_state_effects(all_results, panel_res_heller)
sens_b_state <- state_effects_df %>%
  mutate(b_factor = factor(b, levels = b_values, labels = b_labels_modified)) %>%
  ggplot(aes(x = effect_sd)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_density(aes(color = b_factor, linetype = b_factor, linewidth = b_factor, group = b_factor)) +
  scale_color_manual(name = "b value (original scale)", values = colors_vector) +
  scale_linetype_manual(name = "b value (original scale)", values = linetype_vector) +
  scale_linewidth_manual(name = "b value (original scale)", values = linewidth_vector) +
  labs(x = "Cumulative Effect Estimates (Standardized) ",
       y = "Density", title = "") +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom") +
  guides(color = guide_legend(nrow = 1))
ggsave("figures/FigureF2_sens_b_state.pdf", sens_b_state,
       width = fig_w_full, height = fig_w_full*(3/4), units = "mm",
       device = cairo_pdf, bg = "white")

saveRDS(list(all_results = all_results, dc_sense_results = dc_sense_results,
             b_values_original = b_values_original, b_optimal = b_optimal,
             b_optimal_dc = b_optimal_dc),
        "results/sens_b_results.rds")

message("03_heller_diagnostics.R: done.")
