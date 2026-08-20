## =============================================================================
##  05_simulations.R
##  Calibrated simulation study (Section 5 of the paper, SI section C).
## =============================================================================
# library
suppressPackageStartupMessages({
  library(gpss)
  library(tidyverse)
  library(gridExtra)
  library(parallel)
  library(CausalImpact) # Bayesian structural time-series
  library(zoo)
  library(CausalArima) # C-ARIMA
})
fig_w_full <- 159   # mm; A4 text width with 1-inch margins

## Sample-size simulations
# constants
noise_sd <- sqrt(0.05)            # observation-noise sd of the DGP
tau0     <- 0.6                   # constant effect added to the post-window
H        <- 12L                   # fixed post-treatment window (months)
n_grid   <- seq(12L, 120L, 12L)   # pre-treatment lengths
n_reps   <- 500L                  # replications per cell
n_cores  <- if (.Platform$OS.type == "windows") 1L else max(1L, detectCores() - 1L)

# Gaussian + periodic + linear kernel, base-R mirror of gpss's
# kernel_gaussian_periodic_linear. Used only to draw the "Smooth" truth;
# the GP estimator itself calls gp_its().
kgpl <- function(s, t, b, p) {
  s <- as.numeric(s); t <- as.numeric(t); d <- outer(s, t, "-")
  exp(-(d^2) / b) + exp(-2 * sin(pi * abs(d) / p)^2 / (b / 2)) + outer(s, t, "*")
}

# One simulated series. Time is centred/scaled on the pre-period; a small
# Gaussian bump perturbs the trend; the annual cycle is a sinusoid; tau0 is
# added to the post-window.
make_dgp <- function(scenario, n_pre, seed) {
  t   <- seq_len(n_pre + H)
  z   <- (t - mean(seq_len(n_pre))) / sd(seq_len(n_pre))
  p_dgp <- 12 / sd(seq_len(n_pre)) # annual period on the scaled axis
  set.seed(seed)
  beta <- runif(1, 0.8, 1.3); A  <- runif(1, 0.7, 1.0); ph <- runif(1, 0, 2 * pi)
  ab   <- runif(1, -0.3, 0.3); mu <- runif(1, 8, n_pre - 4); wd <- runif(1, 4, 8)
  bump <- ab * exp(-((t - mu)^2) / (2 * wd^2))
  sea  <- A * sin(2 * pi * t / 12 + ph)
  
  g <- switch(scenario,
              ## random function drawn from the kernel: f(x) = sum_j w_j k(x, z_j)
              kernel_smooth = {
                kn <- runif(10, min(z), max(z))
                f  <- as.numeric(kgpl(z, kn, b = 2, p = p_dgp) %*% rnorm(10))
                1.5 * (f - mean(f[seq_len(n_pre)])) / sd(f[seq_len(n_pre)])
              },
              ## concave, decelerating trend + seasonality + bump
              nonlinear_trend = {
                gg <- 3.0 * beta * (1 - exp(-pmax(t - 2, 0) / (n_pre * 0.22)))
                (gg - mean(gg[seq_len(n_pre)])) / sd(gg[seq_len(n_pre)]) + 0.7 * sea + bump
              },
              ## strong seasonal + saturating (tanh) trend + bump
              trend_seasonal = 1.3 * beta * sin(2 * pi * t / 12 + ph) +
                0.9 * beta * tanh(0.9 * z) + bump,
              stop("unknown scenario"))
  
  y <- g + rnorm(n_pre + H, 0, noise_sd)
  y[(n_pre + 1):(n_pre + H)] <- y[(n_pre + 1):(n_pre + H)] + tau0
  list(y_pre = y[seq_len(n_pre)], y_post = y[(n_pre + 1):(n_pre + H)],
       t_pre = t[seq_len(n_pre)], t_post = t[(n_pre + 1):(n_pre + H)])
}

## estimators
# Each returns effect = y_post - counterfactual over the post-periods and
# hw = half-width of the 95% interval, so coverage is mean(|effect - tau0| <= hw).

# GP via the package's gp_its()
est_gp <- function(t_pre, y_pre, t_post, y_post) {
  n_pre <- length(t_pre)
  tryCatch({
    dates <- seq.Date(as.Date("2000-01-01"), by = "month", length.out = n_pre + H)
    res <- gp_its(y = c(y_pre, y_post), dates = dates, date_treat = dates[n_pre + 1L],
                  covariates  = data.frame(month = as.integer(format(dates, "%m"))),
                  mixed_data  = TRUE, cat_columns = "month",
                  kernel_type = "gaussian_periodic_linear", period = 12,
                  interval_type = "prediction")
    list(effect = res$estimates$tau_t,
         hw     = (res$ci$tau_t_upr - res$ci$tau_t_lwr) / 2)
  }, error = function(e) {
    message("  GP failed: ", conditionMessage(e))
    list(effect = rep(NA_real_, H), hw = rep(NA_real_, H))
  })
}

## Segmented regression: polynomial pre-trend + annual sin/cos harmonic,
## extrapolated. The harmonic (rather than 11 month dummies) keeps the fit
## estimable even at n_pre = 12
est_segmented <- function(t_pre, y_pre, t_post, y_post, degree = 1) {
  ssn <- function(x) data.frame(s = sin(2 * pi * x / 12), c = cos(2 * pi * x / 12))
  d   <- cbind(data.frame(time = t_pre, y = y_pre), ssn(t_pre))
  m   <- if (degree == 1) lm(y ~ time + s + c, d)
  else lm(y ~ poly(time, degree, raw = TRUE) + s + c, d)
  pr  <- predict(m, cbind(data.frame(time = t_post), ssn(t_post)),
                 interval = "prediction", level = 0.95)
  list(effect = y_post - pr[, "fit"], hw = (pr[, "upr"] - pr[, "lwr"]) / 2)
}

## C-ARIMA: auto.arima with the monthly period supplied
est_carima <- function(t_pre, y_pre, t_post, y_post, nboot = 500L) {
  n_pre <- length(t_pre)
  tryCatch({
    dates <- seq.Date(as.Date("2000-01-01"), by = "month", length.out = n_pre + H)
    ce <- CausalArima(y = stats::ts(c(y_pre, y_post), frequency = 12),
                      dates = dates, int.date = dates[n_pre + 1], nboot = nboot)
    list(effect = as.numeric(ce$causal.effect),
         hw     = (as.numeric(ce$forecast_upper) - as.numeric(ce$forecast_lower)) / 2)
  }, error = function(e) {
    message("  C-ARIMA failed: ", conditionMessage(e))
    list(effect = rep(NA_real_, H), hw = rep(NA_real_, H))
  })
}

## CausalImpact with its 12-period seasonal component and a scaled time covariate for the trend
est_causalimpact <- function(t_pre, y_pre, t_post, y_post) {
  n_pre <- length(t_pre)
  tryCatch({
    dates <- seq.Date(as.Date("2000-01-01"), by = "month", length.out = n_pre + H)
    data  <- zoo(cbind(y = c(y_pre, y_post),
                       time = as.numeric(scale(c(t_pre, t_post)))), order.by = dates)
    imp <- CausalImpact(data, pre.period  = c(dates[1],         dates[n_pre]),
                        post.period = c(dates[n_pre + 1], dates[n_pre + H]),
                        model.args  = list(nseasons = 12, season.duration = 1))
    s <- imp$series
    list(effect = as.numeric(tail(s[, "point.effect"], H)),
         hw     = (as.numeric(tail(s[, "point.effect.upper"], H)) -
                     as.numeric(tail(s[, "point.effect.lower"], H))) / 2)
  }, error = function(e) {
    message("  CausalImpact failed: ", conditionMessage(e))
    list(effect = rep(NA_real_, H), hw = rep(NA_real_, H))
  })
}

estimators <- list(
  `GP`                    = est_gp,
  `Segmented (linear)`    = function(tp, yp, tt, yo) est_segmented(tp, yp, tt, yo, 1),
  #`Segmented (quadratic)` = function(tp, yp, tt, yo) est_segmented(tp, yp, tt, yo, 2),
  `C-ARIMA`               = est_carima,
  `CausalImpact`          = est_causalimpact
)

## simulation
# One cell = one (scenario, n_pre) pair; cells run in parallel
scenario_labels <- c(kernel_smooth   = "Smooth",
                     nonlinear_trend = "Nonlinear trend",
                     trend_seasonal  = "Saturating trend")

run_cell <- function(scn, np) {
  message(sprintf("%s, n_pre = %d", scenario_labels[[scn]], np))
  rows <- list()
  for (r in seq_len(n_reps)) {
    d <- make_dgp(scn, np, seed = 7000L + np * 100L + r)
    for (est_name in names(estimators)) {
      fit <- estimators[[est_name]](d$t_pre, d$y_pre, d$t_post, d$y_post)
      e   <- fit$effect - tau0
      rows[[length(rows) + 1]] <- data.frame(
        scenario = scenario_labels[[scn]], estimator = est_name,
        n_pre = np, rep = r,
        bias  = mean(e),
        rmse  = sqrt(mean(e^2)),
        cover = mean(abs(e) <= fit$hw))
    }
  }
  bind_rows(rows)
}
cells <- expand.grid(scenario = names(scenario_labels), n_pre = n_grid,
                     stringsAsFactors = FALSE)
cell_results <- mclapply(seq_len(nrow(cells)),
                         function(i) run_cell(cells$scenario[i], cells$n_pre[i]),
                         mc.cores = n_cores, mc.preschedule = FALSE)
ok <- vapply(cell_results, is.data.frame, logical(1))
if (!all(ok)) stop(sprintf("%d cell(s) failed; inspect cell_results[[%d]]",
                           sum(!ok), which(!ok)[1]))
sim_raw <- bind_rows(cell_results)
saveRDS(sim_raw, "results/sim_samplesize_raw.rds")

## Summarize and plot
sim_summary <- sim_raw %>%
  group_by(scenario, estimator, n_pre) %>%
  summarize(bias_mid = abs(mean(bias, na.rm = TRUE)),
            bias_se  = 1.96 * sd(bias, na.rm = TRUE) / sqrt(sum(!is.na(bias))),
            rmse_mid = mean(rmse, na.rm = TRUE),
            rmse_se  = 1.96 * sd(rmse, na.rm = TRUE) / sqrt(sum(!is.na(rmse))),
            cover    = mean(cover, na.rm = TRUE),
            .groups = "drop")

sim_long <- bind_rows(
  sim_summary %>% transmute(scenario, estimator, n_pre, metric = "Absolute bias",
                            mid = bias_mid, lwr = pmax(bias_mid - bias_se, 0),
                            upr = bias_mid + bias_se),
  sim_summary %>% transmute(scenario, estimator, n_pre, metric = "RMSE",
                            mid = rmse_mid, lwr = pmax(rmse_mid - rmse_se, 0),
                            upr = rmse_mid + rmse_se),
  sim_summary %>% transmute(scenario, estimator, n_pre, metric = "Coverage",
                            mid = cover, lwr = cover, upr = cover)) %>%
  mutate(metric    = factor(metric, levels = c("Absolute bias", "RMSE", "Coverage")),
         scenario  = factor(scenario, levels = scenario_labels),
         estimator = factor(estimator, levels = names(estimators)))

# The quadratic segmented RMSE explodes at the smallest n
#sim_long <- sim_long %>%
#  mutate(across(c(mid, lwr, upr), ~ ifelse(metric == "RMSE", pmin(.x, 2.5), .x)))
reference_lines <- data.frame(metric = factor(c("Absolute bias", "Coverage"),
                                              levels = levels(sim_long$metric)),
                              yint   = c(0, 0.95))
estimator_colors <- c(`GP`                    = "black",
                      `Segmented (linear)`    = "#d73027",
                      #`Segmented (quadratic)` = "#fc8d59",
                      `C-ARIMA`               = "#4575b4",
                      `CausalImpact`          = "#1a9850")
estimator_lines  <- c(`GP`                    = "solid",
                      `Segmented (linear)`    = "dashed",
                      #`Segmented (quadratic)` = "dotted",
                      `C-ARIMA`               = "dotdash",
                      `CausalImpact`          = "longdash")

plot_samplesize <- sim_long %>%
  ggplot(aes(x = n_pre, y = mid, colour = estimator,
             fill = estimator, linetype = estimator)) +
  geom_hline(data = reference_lines, aes(yintercept = yint),
             colour = "grey70", linewidth = 0.3) +
  geom_ribbon(data = . %>% filter(metric != "Coverage"),
              aes(ymin = lwr, ymax = upr), alpha = 0.13, colour = NA) +
  geom_line(linewidth = 0.75) +
  geom_line(data = . %>% filter(estimator == "GP"),
            linewidth = 1.05, colour = "black") +
  facet_grid(metric ~ scenario, scales = "free_y") +
  scale_colour_manual(values = estimator_colors) +
  scale_fill_manual(values = estimator_colors) +
  scale_linetype_manual(values = estimator_lines) +
  labs(x = expression("Pre-treatment length " * italic(n)[pre]), y = "", 
       title = "", colour = "", fill = "", linetype = "") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        strip.background = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5))
ggsave("figures/Figure2_sim_samplesize.pdf", plot_samplesize,
       width = fig_w_full, height = fig_w_full * 0.8, units = "mm",
       device = cairo_pdf, bg = "white")

message("05_simulations.R: done.")
