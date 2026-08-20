## =============================================================================
##  06_theory_figures.R
##  Proof-of-concept illustrations for Supplementary Material B
## =============================================================================
# library
suppressPackageStartupMessages({
  library(gpss) 
  library(tidyverse)
  library(gridExtra)
})
fig_w_full <- 159

set.seed(2026)

## Light kernels and bandwidth selection functions for easier work
k_gauss <- function(t, s, b)    exp(-outer(t, s, function(a, c) (a - c)^2) / b)
k_per   <- function(t, s, b, p) exp(-2 * sin(pi * abs(outer(t, s, "-")) / p)^2 / (b / 2))
k_lin   <- function(t, s)       outer(t, s)
k_comb  <- function(t, s, b, p) k_gauss(t, s, b) + k_per(t, s, b, p) + k_lin(t, s)

select_b <- function(t, p, grid = exp(seq(log(0.002), log(2), length.out = 80))) {
  off <- lower.tri(diag(length(t)))
  v <- vapply(grid, function(b) var(k_comb(t, t, b, p)[off]), numeric(1))
  grid[which.max(v)]
}

p_seas <- 0.8 # e.g., 1.25 seasonal cycles on [0, 1]
sigma_raw <- 0.25 # observation-noise sd
t_support <- seq(0, 0.8, length.out = 400) # dense proxy for the design P_X
b_star <- select_b(t_support, p_seas) # one design-based bandwidth
t_display <- seq(0, 1, length.out = 401)
in_support <- t_display <= 0.8

## targets
# Top row: g* = T_k^{1/2} v from the empirical eigensystem, our source
# condition at the saturation order r = 1/2.  At r = 1/2 the Nystrom extension
# is g*(t) = sum_i w_i k(t, t_i) with w = U c / sqrt(n0), numerically stable
K0   <- k_comb(t_support, t_support, b_star, p_seas) / length(t_support)
eig0 <- eigen(K0, symmetric = TRUE)
keep <- which(eig0$values > 1e-9)
cvec <- rnorm(length(keep)); cvec <- cvec / sqrt(sum(cvec^2))
w0   <- (eig0$vectors[, keep] %*% cvec) / sqrt(length(t_support))
amp  <- 1.3 / sd(as.numeric(k_comb(t_support, t_support, b_star, p_seas) %*% w0))
g_aligned <- function(t) amp * as.numeric(k_comb(t, t_support, b_star, p_seas) %*% w0)

# Bottom row: level shift, outside H_k (discontinuous; hard for our kernel)
g_levelshift <- function(t) 1 + 1.2 * t + 2.4 * (t >= 0.5)

# GP posterior mean
gp_mean <- function(t_train, y, t_new) {
  mu_y <- mean(y)
  sd_y <- sd(y)
  K <- k_comb(t_train, t_train, b_star, p_seas) + diag(1e-10, length(t_train))
  alpha <- solve(K + diag(sigma_raw^2 / sd_y^2, length(t_train)), (y - mu_y) / sd_y)
  mu_y + sd_y * as.numeric(k_comb(t_new, t_train, b_star, p_seas) %*% alpha)
}

## 1. convergence
# Rows fix the target (r = 1/2 member versus level-shift non-member); columns
# fill in the pre-treatment window
ns_grid    <- c(25, 50, 100, 400)
target_labs <- c("italic(r) == 1/2", "g %notin% H[k]")

convergence_lines <- list()
convergence_points <- list()
for (row in 1:2) {
  g_fun <- if (row == 1) g_aligned else g_levelshift
  for (n in ns_grid) {
    t_train <- seq(0, 0.8, length.out = n)
    y <- g_fun(t_train) + rnorm(n, 0, sigma_raw)
    convergence_lines[[length(convergence_lines) + 1]] <- data.frame(
      target = target_labs[row], n_lab = paste0("italic(n) == ", n),
      t = rep(t_display, 2),
      value = c(g_fun(t_display), gp_mean(t_train, y, t_display)),
      series = rep(c("Target", "GP posterior mean"), each = length(t_display)))
    convergence_points[[length(convergence_points) + 1]] <- data.frame(
      target = target_labs[row], n_lab = paste0("italic(n) == ", n),
      t = t_train, y = y)
  }
}
convergence_lines <- bind_rows(convergence_lines) %>%
  mutate(target = factor(target, levels = target_labs),
         n_lab  = factor(n_lab, levels = paste0("italic(n) == ", ns_grid)),
         series = factor(series, levels = c("Target", "GP posterior mean")))
convergence_points <- bind_rows(convergence_points) %>%
  mutate(target = factor(target, levels = target_labs),
         n_lab  = factor(n_lab, levels = paste0("italic(n) == ", ns_grid)))

plot_convergence <- convergence_lines %>%
  ggplot(aes(x = t, y = value)) +
  annotate("rect", xmin = 0.8, xmax = 1, ymin = -Inf, ymax = Inf, fill = "grey93") +
  geom_vline(xintercept = 0.8, linetype = "dotted", colour = "grey45") +
  geom_point(data = convergence_points, aes(x = t, y = y),
             inherit.aes = FALSE, size = 0.1, alpha = 0.3) +
  geom_line(aes(colour = series), linewidth = 0.3) +
  facet_grid(target ~ n_lab, scales = "free_y", labeller = label_parsed) +
  scale_colour_manual(values = c(`Target` = "#C0392B",
                                 `GP posterior mean` = "#2C5F8A")) +
  scale_x_continuous(breaks = c(0, 0.4, 0.8), expand = c(0, 0)) +
  labs(x = "t", y = "", colour = "") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom",
        strip.background = element_blank(),
        panel.grid.minor = element_blank())
ggsave("figures/FigureB5_convergence.pdf", plot_convergence,
       width = fig_w_full, height = fig_w_full * 0.6, units = "mm",
       device = cairo_pdf, bg = "white")

## 2. L2 error rate
# In-support L2 error versus n on log-log axes; the slope gap is the rate gap
# the source condition prices
ns_rate <- c(25, 50, 100, 200, 500, 1000)
n_mc    <- 30

rate_err <- list()
for (n in ns_rate) {
  t_train <- seq(0, 0.8, length.out = n)
  K   <- k_comb(t_train, t_train, b_star, p_seas) + diag(1e-10, n)
  K_new <- k_comb(t_display[in_support], t_train, b_star, p_seas)
  for (row in 1:2) {
    g_fun <- if (row == 1) g_aligned else g_levelshift
    g_train <- g_fun(t_train); g_test <- g_fun(t_display[in_support])
    mse <- replicate(n_mc, {
      y <- g_train + rnorm(n, 0, sigma_raw)
      mu_y <- mean(y); sd_y <- sd(y)
      K_inv <- chol2inv(chol(K + diag(sigma_raw^2 / sd_y^2, n)))
      m <- mu_y + sd_y * as.numeric(K_new %*% (K_inv %*% ((y - mu_y) / sd_y)))
      mean((m - g_test)^2)
    })
    rate_err[[length(rate_err) + 1]] <- data.frame(
      n = n, target = c("aligned", "nonmember")[row], err = sqrt(mean(mse)))
  }
}
rate_err <- bind_rows(rate_err)
rate_slopes <- rate_err %>%
  group_by(target) %>%
  summarize(slope = coef(lm(log(err) ~ log(n)))[2], .groups = "drop")

plot_rates <- rate_err %>%
  ggplot(aes(x = n, y = err, colour = target)) +
  geom_line(linewidth = 0.6) +
  geom_point(aes(shape = target)) +
  scale_x_log10(breaks = ns_rate) +
  scale_y_log10() +
  scale_colour_manual(values = c(aligned = "#2C5F8A", nonmember = "#C0392B"),
                      guide = "none") +
  scale_shape_manual(values = c(aligned = 16, nonmember = 17), guide = "none") +
  annotate("text", x = 70, y = min(rate_err$err[rate_err$target == "aligned"]) * 1.2,
           label = sprintf("italic(r) == 1/2 * ',' ~~ slope == '%.2f'",
                           rate_slopes$slope[rate_slopes$target == "aligned"]),
           parse = TRUE, colour = "#2C5F8A", size = 6, hjust = 0) +
  annotate("text", x = 50, y = max(rate_err$err) * 0.9,
           label = sprintf("g %%notin%% H[k] * ',' ~~ slope == '%.2f'",
                           rate_slopes$slope[rate_slopes$target == "nonmember"]),
           parse = TRUE, colour = "#C0392B", size = 6, hjust = 0) +
  labs(x = expression(italic(n)), y = expression("In-support " * L^2 * " error")) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())
ggsave("figures/FigureB5_rates.pdf", plot_rates,
       width = fig_w_full, height = fig_w_full * 0.8, units = "mm",
       device = cairo_pdf, bg = "white")

## 3. Spectrum and the cost of the trend
# Fitted kernels on the Heller national pre-treatment series
# Panel (a) compares the two spectra; panel (b) reports
# the RKHS norm the standardized trend costs under each kernel, accumulated
# over spectral directions
K_heller <- readRDS("results/K_pre_heller.rds")
stopifnot(all(c("combined", "gaussian", "time") %in% names(K_heller)))
n_scree  <- nrow(K_heller$combined)
trend <- as.numeric(scale(K_heller$time))

spectrum_rows <- list()
for (nm in c("Combined", "Gaussian only")) {
  K   <- if (nm == "Combined") K_heller$combined else K_heller$gaussian
  eig <- eigen(K, symmetric = TRUE)
  lam <- pmax(eig$values, 0)
  ok  <- lam > 1e-8 * lam[1]
  coef2 <- as.numeric(crossprod(eig$vectors[, ok], trend))^2
  spectrum_rows[[nm]] <- data.frame(
    kernel   = nm,
    j        = seq_len(sum(ok)),
    share    = lam[ok] / sum(lam),
    norm_cum = cumsum(coef2 / lam[ok]),
    # constant within kernel, recycled: prior-variance share carried by the
    # trend direction, and the alignment of the leading eigenvector with it
    trend_share = sum(lam[ok] * coef2) / (sum(trend^2) * sum(lam)),
    cor_v1      = abs(cor(eig$vectors[, 1], trend)))
}
spectrum_df <- bind_rows(spectrum_rows) %>%
  mutate(kernel = factor(kernel, levels = c("Combined", "Gaussian only")))

kernel_colors <- c(`Combined` = "#2C5F8A", `Gaussian only` = "#C0392B")
plot_scree <- spectrum_df %>%
  ggplot(aes(x = j, y = share, colour = kernel, shape = kernel)) +
  geom_point(size = 1.3) +
  scale_y_log10() +
  scale_colour_manual(values = kernel_colors) +
  scale_shape_manual(values = c(3, 4)) +
  labs(x = "Eigenvalue index j", y = "Share of trace",
       title = "Fitted Spectra", colour = "", shape = "") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5))

plot_trend_cost <- spectrum_df %>%
  ggplot(aes(x = j, y = norm_cum, colour = kernel, linetype = kernel)) +
  geom_hline(yintercept = 1, linetype = "dotted") +
  annotate("text", x = Inf, y = 1, hjust = 1.05, vjust = -0.6, size = 2.7,
           colour = "grey30", label = "unit-ball budget") +
  geom_step(linewidth = 0.7) +
  scale_colour_manual(values = kernel_colors) +
  scale_linetype_manual(values = c("solid", "dashed")) +
  labs(x = "Eigenvalue index j",
       y = expression("Cumulative " * "||" * g[trend] * "||"[H[k]]^2),
       title = "Cost of Representing the Trend",
       colour = "", linetype = "") +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5))

plot_spectrum <- arrangeGrob(plot_scree, plot_trend_cost, ncol = 2, respect = TRUE)

ggsave("figures/FigureB3_scree.pdf", plot_spectrum,
       width = fig_w_full, height = fig_w_full * 0.5, units = "mm",
       device = cairo_pdf, bg = "white")

# Numbers quoted in the caption of Figure B.3 and in Sections B.3.1-B.3.2
spec_summary <- spectrum_df %>% group_by(kernel) %>%
  summarize(trend_norm     = max(norm_cum),
            trend_budget_B = sqrt(max(norm_cum)),
            trend_top1     = norm_cum[1] / max(norm_cum),
            trend_share    = first(trend_share),
            cor_v1         = first(cor_v1),
            .groups = "drop")
print(spec_summary)

# Lower bound on the Gaussian-only budget: a function within a small
# tolerance of the trend must climb its full rise, and the reproducing
# property caps the climb of a unit-norm function at sqrt(2)
cat(sprintf("trend rise %.2f, bound %.2f, fitted B %.2f\n",
            diff(range(trend)), diff(range(trend)) / sqrt(2),
            spec_summary$trend_budget_B[spec_summary$kernel == "Gaussian only"]))

## 4. Source-condition draws
# Typical targets g = T_k^r v, the same three v in both panels; raising r
# damps the high-frequency eigenfunctions
n_draw_grid <- 300
t_draws <- seq(0, 1, length.out = n_draw_grid)
eig_draws <- eigen(k_comb(t_draws, t_draws, select_b(t_draws, p_seas), p_seas) /
                     n_draw_grid, symmetric = TRUE)
mu_draws  <- pmax(eig_draws$values, 0)
kept      <- which(mu_draws > 1e-10)
phi_draws <- sqrt(n_draw_grid) * eig_draws$vectors[, kept]
mu_draws  <- mu_draws[kept]

n_draws <- 3
coef_draws <- matrix(rnorm(n_draws * length(kept)), n_draws)
coef_draws <- coef_draws / sqrt(rowSums(coef_draws^2))

source_draws <- list()
for (r in c(0, 1/2)) {
  for (i in seq_len(n_draws)) {
    f <- as.numeric(scale(phi_draws %*% (coef_draws[i, ] * mu_draws^(r + 1/2))))
    source_draws[[length(source_draws) + 1]] <- data.frame(
      r_lab = ifelse(r == 0, "italic(r) == 0", "italic(r) == 1/2"),
      draw = factor(i), t = t_draws, value = f)
  }
}
source_draws <- bind_rows(source_draws)

plot_source_draws <- source_draws %>%
  ggplot(aes(x = t, y = value, colour = draw)) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~ r_lab, labeller = label_parsed) +
  scale_colour_manual(values = c("#2C5F8A", "#7A9BB8", "grey45"), guide = "none") +
  scale_x_continuous(labels = ~ sprintf("%g", .x)) +
  labs(x = "t", y = "") +
  theme_bw(base_size = 10) +
  theme(strip.background = element_blank(), panel.grid.minor = element_blank(),
        panel.spacing = unit(1, "lines"))
ggsave("figures/FigureB4_source_draws.pdf", plot_source_draws,
       width = fig_w_full, height = fig_w_full * 0.5, units = "mm",
       device = cairo_pdf, bg = "white")


## 5 Attainment of the worst-case bound
# Function-space reading of Proposition 2. The grey band is the geometric term
# ||k_t^perp||_{H_k} of the posterior variance, scaled back to outcome units:
# the worst-case learning error. Each red curve is an admissible counterfactual
# that agrees with the pre-treatment series, touching its edge at each horizon;
# the bold one does so at the furthest horizon t*=12.
n_pre <- 36; H <- 12; period_att <- 12; s2_att <- 0.06
t_pre <- seq_len(n_pre); t_full <- seq_len(n_pre + H)

# A smooth but clearly nonlinear truth drawn from a Gaussian kernel, plus mild
# seasonality, kept to a modest amplitude; the pre-treatment series is noisy.
zc <- as.numeric(scale(t_full))
kn <- seq(min(zc), max(zc), length.out = 10)
sm <- as.numeric(exp(-outer(zc, kn, function(a, c) (a - c)^2) / 0.8) %*% rnorm(10))
sm <- 1.1 * (sm - mean(sm[t_pre])) / sd(sm[t_pre])
g_att <- sm + 0.45 * sin(2 * pi * t_full / 12)
y_pre <- g_att[t_pre] + rnorm(n_pre, 0, sqrt(s2_att))

# Fit with gpss; the bandwidth, scaling and posterior mean come from the package
Xtr <- matrix(t_pre,  ncol = 1, dimnames = list(NULL, "time"))
Xfu <- matrix(t_full, ncol = 1, dimnames = list(NULL, "time"))
gp_att <- gp_train(X = Xtr, Y = y_pre, kernel_type = "gaussian_periodic_linear",
                   period = period_att, s2 = s2_att, scale = TRUE, time_col = "time")
m_att <- gp_predict(gp_att, Xfu)$Ys_mean_orig

# The kernel primitives above reproduce the gaussian_periodic_linear kernel of
# gpss exactly, so the geometry can be computed in R on the scaled coordinates
# the package selected
kgpl <- function(t, s, b, p) k_gauss(t, s, b) + k_per(t, s, b, p) + k_lin(t, s)
b_att <- gp_att$b; p_att <- gp_att$period_scaled; Ysd <- gp_att$Y.init.sd
xp <- (t_pre  - gp_att$X.init.mean[1]) / gp_att$X.init.sd[1]
xf <- (t_full - gp_att$X.init.mean[1]) / gp_att$X.init.sd[1]
A_att <- kgpl(xp, xp, b_att, p_att) + s2_att * diag(n_pre)
L_att <- chol(A_att)
solveA <- function(r) backsolve(L_att, forwardsolve(t(L_att), r))

# P[j] = ||k_j^perp|| * Ysd, the value an admissible counterfactual attains;
# W[j, ] holds the ridge weights at each horizon.
P <- numeric(length(t_full)); W <- matrix(0, length(t_full), n_pre)
for (j in seq_along(t_full)) {
  ks <- as.numeric(kgpl(xp, xf[j], b_att, p_att))
  w  <- as.numeric(solveA(ks)); W[j, ] <- w
  P[j] <- sqrt(max(kgpl(xf[j], xf[j], b_att, p_att) - sum(ks * w) -
                     s2_att * sum(w^2), 0)) * Ysd
}

# The least favorable counterfactual for horizon jt: the bounded-complexity
# Y(0) that agrees with the pre-treatment record yet spends its whole budget
# on the direction the training periods cannot see, g^* proportional to k^perp
witness_at <- function(jt, sgn = 1) {
  ks <- as.numeric(kgpl(xp, xf[jt], b_att, p_att)); ws <- as.numeric(solveA(ks))
  kp_f   <- as.numeric(kgpl(xf, xf[jt], b_att, p_att)) -
    as.numeric(kgpl(xf, xp, b_att, p_att) %*% ws)
  kp_pre <- as.numeric(kgpl(xp, xf[jt], b_att, p_att)) -
    as.numeric(kgpl(xp, xp, b_att, p_att) %*% ws)
  m_att + sgn * Ysd * (kp_f - as.numeric(W %*% kp_pre)) / (P[jt] / Ysd)
}

jt_bold <- length(t_full)
jt_thin <- n_pre + c(2, 4, 6, 8, 10); sg_thin <- c(1, -1, 1, -1, 1)
post <- t_full >= n_pre + 1
stopifnot(abs(witness_at(jt_bold)[jt_bold] - (m_att + P)[jt_bold]) < 1e-6)
for (i in seq_along(jt_thin)) {
  j <- jt_thin[i]
  stopifnot(abs(witness_at(j, sg_thin[i])[j] - (m_att + sg_thin[i] * P)[j]) < 1e-6)
}

band <- data.frame(t = t_full, lo = m_att - P, hi = m_att + P)
thin <- bind_rows(lapply(seq_along(jt_thin), function(i)
  data.frame(t = t_full[post], y = witness_at(jt_thin[i], sg_thin[i])[post], h = factor(i))))
lines_att <- rbind(
  data.frame(t = t_full,       y = m_att,                     series = "Posterior mean"),
  data.frame(t = t_full[post], y = witness_at(jt_bold)[post], series = "Worst-case counterfactual"))
lines_att$series <- factor(lines_att$series,
                           levels = c("Posterior mean", "Worst-case counterfactual"))
touch <- data.frame(t = t_full[c(jt_thin, jt_bold)],
                    y = c(m_att[jt_thin] + sg_thin * P[jt_thin], (m_att + P)[jt_bold]),
                    bold = c(rep(FALSE, length(jt_thin)), TRUE))

plot_attainment <- ggplot() +
  geom_ribbon(data = band, aes(t, ymin = lo, ymax = hi, fill = "Worst-case bound"),
              colour = "grey55", linewidth = 0.2) +
  geom_vline(xintercept = n_pre + 0.5, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_line(data = thin, aes(t, y, group = h), colour = "#b2182b",
            linewidth = 0.3, alpha = 0.9) +
  geom_line(data = lines_att, aes(t, y, colour = series), linewidth = 0.4) +
  geom_point(data = data.frame(t = t_pre, y = y_pre), aes(t, y),
             colour = "grey25", size = 0.8) +
  geom_point(data = touch, aes(t, y, size = bold), colour = "#b2182b", show.legend = FALSE) +
  scale_size_manual(values = c(`FALSE` = 0.9, `TRUE` = 2)) +
  annotate("text", x = n_pre + 0.5, y = max(band$hi), label = "t[0]", parse = TRUE,
           hjust = 1.3, vjust = 1, size = 5) +
  scale_fill_manual(values = c("Worst-case bound" = adjustcolor("grey60", 0.32))) +
  scale_colour_manual(values = c("Posterior mean" = "black",
                                 "Worst-case counterfactuals" = "#b2182b")) +
  labs(x = "Month", y = "Outcome (outcome SDs)", colour = NULL, fill = NULL) +
  guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2)) +
  theme_bw(base_size = 11) +
  theme(legend.position = "inside", legend.position.inside = c(0.03, 0.05),
        legend.justification = c(0, 0), legend.spacing.y = unit(0, "pt"),
        legend.background = element_rect(fill = adjustcolor("white", 0.65), colour = NA),
        panel.grid.minor = element_blank())
ggsave("figures/FigureB2_attainment.pdf", plot_attainment,
       width = fig_w_full, height = fig_w_full * 0.6, units = "mm",
       device = cairo_pdf, bg = "white")

message("06_theory_figures.R: done.")
