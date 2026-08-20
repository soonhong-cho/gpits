## =============================================================================
##  00_its_helpers.R
##  Local helper functions. All core GP functions are supplied by the gpss package
## =============================================================================
# Load after gpss so that plot() dispatches on the "gp_its" class the package assigns
if (!requireNamespace("gpss", quietly = TRUE)) {
  stop("Package 'gpss' is required: remotes::install_github(\"doeun-kim/gpss\")")
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(sandwich)
  library(lmtest)
  library(dplyr)
})

#' Plot method for gp_its objects
#'
#' Creates a suite of visualizations for GP-ITS analysis including:
#' fitted values with counterfactual, pointwise effects, cumulative effects,
#' and average effects over time.
#'
#' @param x A gp_its object from gp_its()
#' @param alpha Significance level for confidence intervals (default = 0.05)
#' @param y0_color Color for counterfactual line and ribbon (default = "red")
#' @param y0_alpha Transparency for counterfactual elements (default = 0.6)
#' @param placebo_color Color for placebo period highlighting (default = "#4671D5")
#' @param point_size Size of data points (default = 1)
#' @param ... Additional arguments (not used)
#'
#' @return A list containing four ggplot objects:
#'   \item{plot_fit}{Main fit plot showing observed data, pre-treatment fit, and counterfactual}
#'   \item{plot_pointwise}{Pointwise treatment effects over time}
#'   \item{plot_cum}{Cumulative treatment effects over time}
#'   \item{plot_avg}{Average treatment effects over time}
#'
#' @examples
#' \dontrun{
#' its_result <- gp_its(y, dates, date_treat)
#' plots <- plot(its_result)
#' plots$plot_fit
#' plots$plot_pointwise
#' 
#' # Combine plots using patchwork
#' library(patchwork)
#' plots$plot_fit / (plots$plot_pointwise | plots$plot_cum)
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_line geom_ribbon geom_vline
#'   geom_hline scale_color_manual scale_linetype_manual labs theme_bw guides
#'   guide_legend
#' @export
plot.gp_its <- function(x, alpha = 0.05, y0_color = "red", y0_alpha = 0.6,
                        placebo_color = "#4671D5", point_size = 1, ...) {
  
  # Input validation
  if (!inherits(x, "gp_its")) {
    stop("Input must be an object of class 'gp_its'.", call. = FALSE)
  }
  
  # Extract common elements
  dates <- x$dates
  date_treat <- x$date_treat
  estimates <- x$estimates
  ci <- x$ci
  time_id_treat <- x$time_id_treat
  time_id_post <- x$time_id_post
  id_time_std <- x$time_id - time_id_treat
  has_placebo <- !is.null(x$placebo_estimates)
  
  # Build kernel info
  kernel_label <- x$kernel_type
  if (!is.null(x$gp_model$period_original)) {
    kernel_label <- sprintf("%s (period=%s)", kernel_label, x$gp_model$period_original)
  }
  
  ## Plot 1: Main Fit Plot
  df_observed <- data.frame(dates = dates, y = x$y)
  df_pre_fit <- data.frame(
    dates = x$dates_pre,
    y_fit = x$y_pre_fitted,
    y_lwr = x$y_pre_lwr,
    y_upr = x$y_pre_upr
  )
  df_post_cf <- data.frame(
    dates = x$dates_post,
    y_cf = x$y0_hat,
    y_lwr = x$y0_hat_lwr,
    y_upr = x$y0_hat_upr
  )
  
  plot_fit <- ggplot(df_observed, aes(x = dates, y = y)) +
    geom_vline(aes(xintercept = date_treat, 
                   linetype = paste(date_treat))) +
    geom_ribbon(data = df_pre_fit, 
                aes(x = dates, ymin = y_lwr, ymax = y_upr),
                fill = "lightgrey", alpha = 0.5, inherit.aes = FALSE) +
    geom_line(data = df_pre_fit, 
              aes(x = dates, y = y_fit)) +
    geom_ribbon(data = df_post_cf, 
                aes(x = dates, ymin = y_lwr, ymax = y_upr),
                fill = y0_color, alpha = max(0, y0_alpha - 0.3), 
                inherit.aes = FALSE) +
    geom_line(data = df_post_cf, 
              aes(x = dates, y = y_cf, color = "Counterfactual"),
              linetype = "dashed", alpha = y0_alpha) +
    geom_point(aes(color = "Observed"), size = point_size) +
    scale_color_manual(
      name = "Outcome",
      breaks = c("Observed", "Counterfactual"),
      values = c("Observed" = "black", "Counterfactual" = y0_color),
      labels = c("Observed Y", "Counterfactual Y")
    ) +
    scale_linetype_manual(name = "Treatment", values = "dashed") +
    labs(x = "Time", y = "Outcome",
         title = paste("GP-ITS with", kernel_label, "kernel")) +
    theme_bw() +
    guides(color = guide_legend(order = 1),
           linetype = guide_legend(order = 2))
  
  ## Plot 2: Pointwise Effects (with optional placebo)
  df_pointwise <- data.frame(
    time = id_time_std[time_id_post],
    effect = estimates$tau_t,
    lwr = ci$tau_t_lwr,
    upr = ci$tau_t_upr
  )
  # Prepend placebo if available
  if (has_placebo) {
    df_placebo <- data.frame(
      time = id_time_std[x$placebo_estimates$time_id],
      effect = x$placebo_estimates$tau,
      lwr = x$placebo_estimates$ci_lwr,
      upr = x$placebo_estimates$ci_upr
    )
    df_pointwise <- rbind(df_placebo, df_pointwise)
  }
  
  plot_pointwise <- ggplot(df_pointwise, aes(x = time, y = effect)) +
    geom_hline(yintercept = 0, color = "grey", linetype = "dashed") +
    geom_vline(xintercept = 0, color = "black", linetype = "dashed", linewidth = 1) +
    geom_ribbon(aes(ymin = lwr, ymax = upr),  fill = "lightgrey", alpha = 0.5) +
    geom_line() +
    geom_point(size = point_size)
  
  # Overlay placebo ribbon if present
  if (has_placebo) {
    plot_pointwise <- plot_pointwise +
      geom_ribbon(
        data = df_pointwise[df_pointwise$time <= 0, ],
        aes(ymin = lwr, ymax = upr),
        fill = placebo_color, alpha = 0.3
      )
  }
  plot_pointwise <- plot_pointwise +
    labs(x = "Time Since Treatment",  y = "Pointwise Effect",
         title = if (has_placebo) "Pointwise Treatment Effects (with Placebo)" 
         else "Pointwise Treatment Effects") +
    theme_bw()
  
  ## Plot 3: Cumulative Effects
  df_cumulative <- data.frame(
    time = id_time_std[time_id_post],
    effect = estimates$tau_cum,
    lwr = ci$tau_cum_lwr,
    upr = ci$tau_cum_upr
  )
  plot_cum <- ggplot(df_cumulative, aes(x = time, y = effect)) +
    geom_hline(yintercept = 0, color = "grey", linetype = "dashed") +
    geom_vline(xintercept = 0, color = "black", linetype = "dashed", linewidth = 1) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "lightgrey", alpha = 0.6) +
    geom_line() +
    geom_point(size = point_size) +
    labs(x = "Time Since Treatment", y = "Cumulative Effect",
         title = "Cumulative Treatment Effects") +
    theme_bw()
  
  ## Plot 4: Average Effects
  df_average <- data.frame(
    time = id_time_std[time_id_post],
    effect = estimates$tau_avg,
    lwr = ci$tau_avg_lwr,
    upr = ci$tau_avg_upr
  )
  plot_avg <- ggplot(df_average, aes(x = time, y = effect)) +
    geom_hline(yintercept = 0, color = "grey", linetype = "dashed") +
    geom_vline(xintercept = 0, color = "black", linetype = "dashed", linewidth = 1) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), 
                fill = "lightgrey", alpha = 0.5) +
    geom_line() +
    geom_point(size = point_size) +
    labs(x = "Time Since Treatment", y = "Average Effect",
         title = "Average Treatment Effects") +
    theme_bw()
  list(plot_fit = plot_fit, plot_pointwise = plot_pointwise,
       plot_cum = plot_cum, plot_avg = plot_avg)
}


#' Aggregate multiple gp_its objects
#' @export
aggregate_gp_its <- function(gp_its_list, 
                             unit_names = NULL, 
                             verbose = FALSE){
  
  if (!is.list(gp_its_list)) {stop("Input must be a list of gp_its objects")}
  is_valid <- sapply(gp_its_list, function(x) {
    inherits(x, "gp_its") && !is.null(x$estimates)
  })
  if (sum(is_valid) == 0) {stop("No valid gp_its objects found in the list")}
  
  # Filter to valid results only
  valid_results <- gp_its_list[is_valid]
  n_units <- length(valid_results)
  n_periods <- length(valid_results[[1]]$estimates$tau_t)
  
  # Set unit names
  if (is.null(unit_names)) {
    unit_names <- paste0("Unit_", which(is_valid))
  } else {
    unit_names <- unit_names[is_valid]
  }
  if (verbose) {cat(sprintf("Aggregating %d valid GP-ITS results...\n", n_units))}
  
  ## Extract Matrices
  # Point estimates
  tau_t_matrix <- sapply(valid_results, function(x) x$estimates$tau_t)
  tau_cum_matrix <- sapply(valid_results, function(x) x$estimates$tau_cum)
  tau_avg_matrix <- sapply(valid_results, function(x) x$estimates$tau_avg)
  # Standard errors
  se_t_matrix <- sapply(valid_results, function(x) x$se$tau_t_se)
  se_cum_matrix <- sapply(valid_results, function(x) x$se$tau_cum_se)
  se_avg_matrix <- sapply(valid_results, function(x) x$se$tau_avg_se)
  # Handle single period case
  if (n_periods == 1) {
    tau_t_matrix <- matrix(tau_t_matrix, nrow = 1)
    tau_cum_matrix <- matrix(tau_cum_matrix, nrow = 1)
    tau_avg_matrix <- matrix(tau_avg_matrix, nrow = 1)
    se_t_matrix <- matrix(se_t_matrix, nrow = 1)
    se_cum_matrix <- matrix(se_cum_matrix, nrow = 1)
    se_avg_matrix <- matrix(se_avg_matrix, nrow = 1)
  }
  
  ## Compute ATE_s (Average across units at each time)
  ATE_s <- data.frame(
    time = 1:n_periods,
    # Point estimates: simple average
    tau_t = rowMeans(tau_t_matrix, na.rm = TRUE),
    tau_cum = rowMeans(tau_cum_matrix, na.rm = TRUE),
    tau_avg = rowMeans(tau_avg_matrix, na.rm = TRUE),
    
    # Standard errors
    tau_t_se = apply(se_t_matrix, 1, function(x) sqrt(sum(x^2, na.rm = TRUE) /n_units)),
    tau_cum_se = apply(se_cum_matrix, 1, function(x) sqrt(sum(x^2, na.rm = TRUE) / n_units )),
    tau_avg_se = apply(se_avg_matrix, 1, function(x) sqrt(sum(x^2, na.rm = TRUE) / n_units))
  )
  # Add confidence intervals
  ATE_s <- ATE_s |>
    mutate(
      tau_t_lwr = tau_t - 1.96 * tau_t_se,
      tau_t_upr = tau_t + 1.96 * tau_t_se,
      tau_cum_lwr = tau_cum - 1.96 * tau_cum_se,
      tau_cum_upr = tau_cum + 1.96 * tau_cum_se,
      tau_avg_lwr = tau_avg - 1.96 * tau_avg_se,
      tau_avg_upr = tau_avg + 1.96 * tau_avg_se
    )
  
  ## Process Placebo Effects (if requested)
  # Check if placebo results exist
  has_placebo <- sapply(valid_results, function(x) !is.null(x$placebo_estimates))
  placebo_ATE_s <- NULL
  placebo_summary <- NULL
  if (any(has_placebo)) {
    if (verbose) {
      cat(sprintf("Processing placebo effects from %d units...\n", sum(has_placebo)))
    }
    # Extract placebo effects from units that have them
    placebo_results <- valid_results[has_placebo]
    n_placebo_units <- length(placebo_results)
    # Get placebo periods (should be same across units)
    placebo_periods <- unique(sapply(placebo_results, function(x) nrow(x$placebo_estimates)))
    if (length(placebo_periods) > 1) {
      warning("Different numbers of placebo periods across units. Using minimum.")
      placebo_periods <- min(placebo_periods)
    }
    
    # Extract placebo matrices
    placebo_tau_matrix <- matrix(NA, nrow = placebo_periods, ncol = n_placebo_units)
    placebo_se_matrix <- matrix(NA, nrow = placebo_periods, ncol = n_placebo_units)
    for (i in 1:n_placebo_units) {
      unit_placebo <- placebo_results[[i]]$placebo_estimates
      placebo_tau_matrix[, i] <- unit_placebo$tau[1:placebo_periods]
      placebo_se_matrix[, i] <- unit_placebo$se[1:placebo_periods]
    }
    
    # Aggregate placebo effects (ATE_s for placebo period)
    placebo_ATE_s <- data.frame(
      time = -(placebo_periods:1),  # Negative time for pre-treatment
      tau_t = rowMeans(placebo_tau_matrix, na.rm = TRUE),
      tau_t_se = apply(placebo_se_matrix, 1, function(x) sqrt(sum(x^2, na.rm = TRUE) / n_placebo_units ))
    )
    placebo_ATE_s <- placebo_ATE_s |>
      mutate(tau_t_lwr = tau_t - 1.96 * tau_t_se,
             tau_t_upr = tau_t + 1.96 * tau_t_se, period = "Placebo")
    
    # Placebo summary statistics
    placebo_summary <- list(
      n_units_with_placebo = n_placebo_units,
      n_placebo_periods = placebo_periods,
      mean_placebo_effect = mean(placebo_ATE_s$tau_t),
      sd_placebo_effect = sd(placebo_ATE_s$tau_t),
      max_abs_placebo = max(abs(placebo_ATE_s$tau_t)),
      # Check how many placebo CIs contain zero
      placebo_cis_contain_zero = sum(placebo_ATE_s$tau_t_lwr <= 0 & placebo_ATE_s$tau_t_upr >= 0),
      placebo_coverage = sum(placebo_ATE_s$tau_t_lwr <= 0 & placebo_ATE_s$tau_t_upr >= 0) / placebo_periods
    )
    if (verbose) {
      cat(sprintf("Placebo check: %d/%d periods have CIs containing zero (%.1f%% coverage)\n",
                  placebo_summary$placebo_cis_contain_zero,
                  placebo_summary$n_placebo_periods,
                  placebo_summary$placebo_coverage * 100))
    }
  }
  
  ## Compute ATE_i (Average across time for each unit)
  ATE_i <- data.frame(
    unit = unit_names,
    # Use the final tau_avg (average over all post-treatment periods)
    effect = sapply(valid_results, function(x) tail(x$estimates$tau_avg, 1)),
    se = sapply(valid_results, function(x) tail(x$se$tau_avg_se, 1))
  )
  ATE_i <- ATE_i |>
    mutate(
      lwr = effect - 1.96 * se,
      upr = effect + 1.96 * se,
      significant = (lwr > 0) | (upr < 0)
    ) |>
    arrange(desc(effect))
  
  ## Compute ATE (Overall average across units and time)
  # Average of unit-specific averages (more stable)
  ATE <- mean(ATE_i$effect, na.rm = TRUE)
  ATE_se <- sqrt(sum(ATE_i$se^2, na.rm = TRUE) / n_units)
  ATE <- list(effect = ATE, se = ATE_se,
              lwr = ATE - 1.96 * ATE_se, upr = ATE + 1.96 * ATE_se)
  
  ## Create Summary Statistics
  summary_stats <- list(
    n_units = n_units,
    n_periods = n_periods,
    n_total = sum(is_valid),
    n_valid = n_units,
    
    # Time patterns
    max_effect = max(ATE_s$tau_t),
    max_effect_time = which.max(ATE_s$tau_t),
    min_effect = min(ATE_s$tau_t),
    min_effect_time = which.min(ATE_s$tau_t),
    
    # Unit heterogeneity
    n_significant_units = sum(ATE_i$significant),
    effect_sd_across_units = sd(ATE_i$effect),
    top_unit = ATE_i$unit[1],
    top_effect = ATE_i$effect[1],
    bottom_unit = tail(ATE_i$unit, 1),
    bottom_effect = tail(ATE_i$effect, 1)
  )
  
  # Add placebo summary if available
  if (!is.null(placebo_summary)) {
    summary_stats$placebo <- placebo_summary
  }
  plots <- aggregate_plots(ATE_s, ATE_i, n_units, placebo_ATE_s)
  results <- list(
    ATE_s = ATE_s,          # Average across units at each time
    ATE_i = ATE_i,          # Average across time for each unit
    ATE = ATE,              # Overall average
    placebo_ATE_s = placebo_ATE_s,  # Placebo effects (if available)
    summary = summary_stats,
    plots = plots,
    matrices = list(
      tau_t = tau_t_matrix,
      tau_cum = tau_cum_matrix,
      tau_avg = tau_avg_matrix,
      se_t = se_t_matrix,
      se_cum = se_cum_matrix,
      se_avg = se_avg_matrix
    )
  )
  class(results) <- "gp_its_aggregate"
  return(results)
}

## Plotting Function
aggregate_plots <- function(ATE_s, ATE_i, n_units, placebo_ATE_s = NULL) {
  # 1. Pointwise effects (ATE_s)
  time_adjusted <- ATE_s$time - 1 #Adjust time for treatment effects to start at 0
  
  # Start with treatment effects
  df_pointwise <- data.frame(
    time = time_adjusted,
    effect = ATE_s$tau_t,
    lwr = ATE_s$tau_t_lwr,
    upr = ATE_s$tau_t_upr
  )
  
  # If placebo estimates exist, combine them with treatment effects
  if (!is.null(placebo_ATE_s)) {
    df_placebo <- data.frame(
      time = placebo_ATE_s$time,  # Already negative, ending at -1
      effect = placebo_ATE_s$tau_t,
      lwr = placebo_ATE_s$tau_t_lwr,
      upr = placebo_ATE_s$tau_t_upr
    )
    df_pointwise <- rbind(df_placebo, df_pointwise)
  }
  
  # Now plot as one continuous series
  plot_pointwise <- ggplot(df_pointwise, aes(x = time, y = effect)) +
    geom_vline(xintercept = 0, color = "black", linetype = "dashed", linewidth = 1) +
    geom_hline(yintercept = 0, color = "grey", linetype = "dashed") +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "lightgrey", alpha = 0.5) +
    geom_line() +
    geom_point(size = 1) +
    labs(x = "Time Since Treatment", y = "Average Treatment Effect", 
         title = sprintf("Average Treatment Effects (N=%d)", n_units)) +
    theme_bw()
  
  # If placebo exists, overlay placebo portion with different color
  if (!is.null(placebo_ATE_s)) {
    placebo_color <- "#4671D5"
    plot_pointwise <- plot_pointwise +
      # Placebo periods ends at t-1; but just for plotting, include 0 to placebo 
      # (to fill placbeo color between -1 and 0)
      geom_ribbon(data = subset(df_pointwise, time < 1),
                  aes(ymin = lwr, ymax = upr), 
                  fill = placebo_color, alpha = 0.3) +
      labs(title = sprintf("Average Treatment Effects with Placebo Tests (N=%d)", n_units))
  }
  
  # 2. Cumulative effects
  plot_cumulative <- ggplot(ATE_s, aes(x = time_adjusted, y = tau_cum)) +
    geom_hline(yintercept = 0, color = "grey", linetype = "dashed") +
    geom_ribbon(aes(ymin = tau_cum_lwr, ymax = tau_cum_upr),
                fill = "lightgrey", alpha = 0.5) +
    geom_line() +
    geom_point(size = 1) +
    labs(x = "Time Since Treatment", 
         y = "Cumulative Effect",
         title = "Cumulative Treatment Effects") +
    theme_bw()
  
  # 3. Average effects over time
  plot_average <- ggplot(ATE_s, aes(x = time_adjusted, y = tau_avg)) +
    geom_hline(yintercept = 0, color = "grey", linetype = "dashed") +
    geom_ribbon(aes(ymin = tau_avg_lwr, ymax = tau_avg_upr),
                fill = "lightgrey", alpha = 0.5) +
    geom_line() +
    geom_point(size = 1) +
    labs(x = "Time Since Treatment", 
         y = "Average Effect",
         title = "Average Treatment Effects") +
    theme_bw()
  
  # 4. Unit heterogeneity
  # Select units to plot (top and bottom effects, or significant ones)
  units_to_plot <- ATE_i |>
    mutate(unit = factor(unit, levels = unit[order(effect)]))
  
  plot_units <- ggplot(units_to_plot, aes(x = unit, y = effect)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey") +
    geom_errorbar(aes(ymin = lwr, ymax = upr), width = 0.2, linewidth = 0.6) +
    geom_point(size = 1) +
    coord_flip() +
    labs(x = "", 
         y = "Average Treatment Effect",
         title = sprintf("Unit-Specific Effects (ATE_i, showing %d/%d units)", 
                         nrow(units_to_plot), nrow(ATE_i))) +
    theme_bw() +
    theme(axis.text.y = element_text(size = rel(0.8)))
  
  return(list(
    pointwise = plot_pointwise,
    cumulative = plot_cumulative,
    average = plot_average,
    units = plot_units
  ))
}

#' Print method for gp_its_aggregate objects
#' @export
print.gp_its_aggregate <- function(x, digits = 3, ...) {
  cat("\n========================================\n")
  cat("GP-ITS Aggregated Results\n")
  cat("========================================\n\n")
  
  cat(sprintf("Units: %d valid out of %d total\n", 
              x$summary$n_valid, x$summary$n_total))
  cat(sprintf("Post-treatment time periods: %d\n", x$summary$n_periods))
  
  cat("\n--- Overall ATE ---\n")
  cat(sprintf("Effect: %.*f (SE: %.*f)\n", 
              digits, x$ATE$effect, digits, x$ATE$se))
  cat(sprintf("95%% CI: [%.*f, %.*f]\n", 
              digits, x$ATE$lwr, digits, x$ATE$upr))
  
  cat("\n--- Time Patterns (ATE_s) ---\n")
  cat(sprintf("Final average effect: %.*f (SE: %.*f)\n",
              digits, tail(x$ATE_s$tau_avg, 1), 
              digits, tail(x$ATE_s$tau_avg_se, 1)))
  
  cat("\n--- Unit Heterogeneity (ATE_i) ---\n")
  cat(sprintf("Significant units: %d/%d\n",
              x$summary$n_significant_units, x$summary$n_valid))
  cat(sprintf("Effect SD across units: %.*f\n",
              digits, x$summary$effect_sd_across_units))
  cat(sprintf("Top unit: %s (%.*f)\n",
              x$summary$top_unit, digits, x$summary$top_effect))
  cat(sprintf("Bottom unit: %s (%.*f)\n",
              x$summary$bottom_unit, digits, x$summary$bottom_effect))
  
  cat("\n========================================\n")
  invisible(x)
}

# ============================================================================
# Helper Function to Fit Multiple Units
# ============================================================================
#' Fit GP-ITS for multiple units in panel data
#' @param df Panel data frame with unit identifier
#' @param unit_col Name of column containing unit IDs
#' @param y_col Name of outcome column
#' @param date_col Name of date column
#' @param date_treat Treatment date
#' @param covariates_formula Optional formula for covariates
#' @param kernel_type Kernel type for GP
#' @param period Period for periodic kernels
#' @param placebo_check Whether to run placebo checks
#' @param verbose Print progress
fit_panel_gp_its <- function(df,
                             unit_col,
                             y_col, 
                             date_col,
                             date_treat,
                             covariate_cols = NULL,
                             cat_columns = NULL,
                             kernel_type = "gaussian",
                             period = NULL,
                             placebo_check = FALSE,
                             placebo_periods = NULL,
                             interval_type = c("prediction", "confidence"),
                             alpha = 0.05,
                             verbose = FALSE) {
  
  units <- unique(df[[unit_col]])
  n_units <- length(units)
  if (verbose) {
    cat(sprintf("Fitting GP-ITS for %d units...\n", n_units))
    pb <- txtProgressBar(min = 0, max = n_units, style = 3)
  }
  # Fit each unit
  unit_results <- lapply(seq_along(units), function(i) {
    if (verbose) setTxtProgressBar(pb, i)
    df_unit <- df[df[[unit_col]] == units[i], ]
    covariates <- NULL
    if (!is.null(covariate_cols)) {
      covariates <- df_unit[, covariate_cols, drop = FALSE]
      # Ensure column names are preserved even for a single column
      if (ncol(covariates) == 1) {
        colnames(covariates) <- covariate_cols
      }
    }
    
    tryCatch({
      gpss::gp_its(
        y = df_unit[[y_col]],
        dates = df_unit[[date_col]],
        date_treat = date_treat,
        covariates = covariates,
        kernel_type = kernel_type,
        period = period,
        scale = TRUE,
        optimize = TRUE,
        interval_type = interval_type,
        alpha = alpha,
        placebo_check = placebo_check,
        placebo_periods = placebo_periods,
        verbose = FALSE,
        mixed_data = !is.null(cat_columns), # Auto-enable if cat_columns provided
        cat_columns = cat_columns
      )
    }, error = function(e) {
      if (verbose) cat(sprintf("\nFailed to fit %s: %s\n", units[i], e$message))
      NULL
    })
  })
  
  if (verbose) {
    close(pb)
    cat("\n")
  }
  names(unit_results) <- units # Name the list elements
  return(unit_results)
}

#' Segmented-regression placebo check
#' Fits a segmented regression at each of `period_before` placebo treatment
#' dates preceding the actual onset and returns the placebo level-shift
#' coefficient with HC1 robust intervals.
#' @param df data frame with a `date` column and an integer `time_index` column
#' @param actual_treatment_date the true treatment date
#' @param outcome name of the outcome column (string)
#' @param period_before number of placebo dates before the actual onset
#' @param polynomial "linear", "quadratic" or "cubic" time trend
#' @param time_factor optional seasonal factor column name (e.g. "month", "day")
#' @return data frame with date, estimate, se, lwr, upr, sig
run_segmented_placebo <- function(df, actual_treatment_date, outcome, period_before = 12,
                                  polynomial = "linear", time_factor = NULL) {

  actual_treatment_idx <- which(df$date == actual_treatment_date)
  placebo_indices <- seq(actual_treatment_idx - period_before, actual_treatment_idx - 1)

  results <- list()
  for(placebo_idx in placebo_indices) {
    df_subset <- df |>
      filter(time_index <= placebo_idx) |>
      mutate(after = as.numeric(time_index >= placebo_idx),
             time_since_treatment = time_index - placebo_idx)

    formula_core <- switch(polynomial,
                           "linear" = paste0(outcome, " ~ after*time_since_treatment"),
                           "quadratic" = paste0(outcome, " ~ after*time_since_treatment + I(time_since_treatment^2) + after:I(time_since_treatment^2)"),
                           "cubic" = paste0(outcome, " ~ after*time_since_treatment + I(time_since_treatment^2) + after:I(time_since_treatment^2) + I(time_since_treatment^3) + after:I(time_since_treatment^3)")
    )
    if (!is.null(time_factor)) {
      seg_formula_string <- paste(formula_core, "+", time_factor)
    } else {
      seg_formula_string <- formula_core
    }
    seg_formula <- as.formula(seg_formula_string)

    fit <- lm(seg_formula, data = df_subset)
    coef_val <- coef(fit)["after"]
    # HC1 robust covariance matrix, allowing the variance of residuals to differ between pre- and post-
    vcov <- sandwich::vcovHC(fit, type = "HC1")
    ci <- lmtest::coefci(fit, vcov. = vcov)
    se_val <- sqrt(diag(vcov))["after"]
    lwr <- ci["after", "2.5 %"]
    upr <- ci["after", "97.5 %"]

    results[[length(results) + 1]] <- data.frame(
      date = df$date[placebo_idx],
      estimate = coef_val,
      se = se_val,
      lwr = lwr,
      upr = upr,
      sig = abs(coef_val/se_val) > 1.96
    )
  }
  bind_rows(results)
}
