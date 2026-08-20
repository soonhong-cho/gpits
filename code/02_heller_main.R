## =============================================================================
##  02_heller_main.R
##  Main empirical application: District of Columbia v. Heller (2008) and
##  monthly handgun background checks
## =============================================================================
# library
suppressPackageStartupMessages({
  library(gpss)
  library(tidyverse)
  library(grid)
  library(gridExtra)
})
source("code/00_its_helpers.R")
fig_w_full <- 159

## Panel-label helper
panel_tag <- function(p, tag) {
  p + labs(tag = tag) +
    theme(plot.tag = element_text(face = "bold", size = 12),
          plot.tag.position = c(0.01, 0.99))
}

## data
heller <- readRDS("results/df_heller.rds")
df_heller   <- heller$df_heller
treat_date  <- heller$treat_date

## 1. Analyses
# Single unit
df_dc <- df_heller %>%
  filter(state==c("District of Columbia"))

df_wa <- df_heller %>%
  filter(state==c("Washington"))

res_dc <- gp_its(
  y = df_dc$handgun_rate,
  dates = df_dc$date,
  date_treat = treat_date,
  covariates = data.frame(month = df_dc$month),
  mixed_data = TRUE,
  cat_columns = "month",
  kernel_type = "gaussian_periodic_linear",
  period = 12,
  interval_type = "prediction",
  placebo_check = TRUE,
  placebo_periods = 4,
  verbose = FALSE
)

res_wa <- gp_its(
  y = df_wa$handgun_rate,
  dates = df_wa$date,
  date_treat = treat_date,
  covariates = data.frame(month = df_wa$month),
  mixed_data = TRUE,
  cat_columns = "month",
  kernel_type = "gaussian_periodic_linear",
  period = 12,
  interval_type = "prediction",
  placebo_check = TRUE,
  placebo_periods = 4,
  verbose = FALSE
)
saveRDS(list(res_dc = res_dc, res_wa = res_wa, df_dc = df_dc, df_wa = df_wa),
        "results/res_dc_wa.rds")

## Figure 3
p_dc_fit <- plot(res_dc)$plot_fit +
  scale_x_date(date_labels="%b\n%Y") +
  labs(x="Months", y="Handgun Background Checks", title="") +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position.inside = c(.25, 0.78),
        legend.key.size = unit(0, "line"),
        legend.key.height=unit(0.7, "line"),
        legend.spacing.y = unit(0, "line"),
        legend.text = element_text(size = 8),
        legend.box.background = element_rect(color="grey"),
        legend.title = element_blank()) +
  guides(color=guide_legend(position = "inside"),
         linetype=guide_legend(position = "inside"))

p_dc_eff <- plot(res_dc)$plot_pointwise +
  scale_x_continuous(breaks=c(-6, -3, 0, 3)) +
  labs(x="Months Since Heller Decision",
       y="Effect of Heller Decision",
       title="") +
  lims(y=c(-2, 10)) +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position="none")

p_wa_fit <- plot(res_wa)$plot_fit +
  scale_x_date(date_labels="%b\n%Y") +
  labs(x="Months", y="Handgun Background Checks", title="") +
  theme_bw(base_size = 9) +
  theme(legend.position="none") +
  guides(color=guide_legend(position = "inside"),
         linetype=guide_legend(position = "inside"))

p_wa_eff <- plot(res_wa)$plot_pointwise +
  scale_x_continuous(breaks=c(-6, -3, 0, 3)) +
  labs(x="Months Since Heller Decision", y="Effect of Heller Decision", title="") +
  lims(y=c(-35, 70)) +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position="none")

# ADd panel letters
plot_heller_dc <- arrangeGrob(panel_tag(p_dc_fit, "A"), panel_tag(p_dc_eff, "B"),
                              respect=TRUE, ncol=2,
                              left = textGrob("District of Columbia", rot = 90,
                                              gp=gpar(fontsize=13, font=2)))
plot_heller_wa <- arrangeGrob(panel_tag(p_wa_fit, "C"), panel_tag(p_wa_eff, "D"),
                              respect=TRUE, ncol=2,
                              left = textGrob("Washington State", rot = 90,
                                              gp=gpar(fontsize=13, font=2)))
arranged_plot <- arrangeGrob(plot_heller_dc, plot_heller_wa, nrow=2)
ggsave("figures/Figure3_heller_dc_wa.pdf", arranged_plot,
       width = fig_w_full, height = fig_w_full * 0.85, units = "mm",
       device = cairo_pdf, bg = "white")

#for slide
#ggsave("figures/plot_heller_dc.png", width=8, height=4, plot_heller_dc)
#ggsave("figures/plot_heller_wa.png", width=8, height=4, plot_heller_wa)


## Panel GP-ITS (multiple units)
panel_res_heller <- fit_panel_gp_its(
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
  verbose = FALSE
)
saveRDS(panel_res_heller, "results/panel_res_heller.rds")

unit_names <- names(panel_res_heller)

agg_heller <- aggregate_gp_its(
  gp_its_list = panel_res_heller,
  unit_names = unit_names,
  verbose = FALSE
)
saveRDS(agg_heller, "results/agg_heller.rds")

heller_by_time <-
  aggregate_plots(agg_heller$ATE_s, agg_heller$ATE_i, length(unit_names),
                  placebo_ATE_s = agg_heller$placebo_ATE_s)$pointwise$data %>%
  ggplot(aes(x=time, y=effect)) +
  geom_hline(yintercept=0, linetype="dashed") +
  geom_vline(xintercept=0, linetype="dashed") +
  geom_ribbon(aes(x = time, ymin=lwr, ymax=upr), fill="lightgrey", alpha=0.5) +
  geom_ribbon(data = .%>% filter(time < 1),
              aes(ymin = lwr, ymax = upr),
              fill = "#4671D5", alpha = 0.3) +
  geom_line() + geom_point() +
  lims(y=c(-50, 150)) +
  labs(y="", x="Months Since Heller Decision", title = "National Average Effect ") +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(hjust = 0.5))

# Plot by state
heller_by_state_cum <-
  data.frame(
    unit = colnames(agg_heller$matrices$tau_cum),
    effect_cum = agg_heller$matrices$tau_cum[nrow(agg_heller$matrices$tau_cum), ],
    se_cum = agg_heller$matrices$se_cum[nrow(agg_heller$matrices$se_cum), ],
    # Get pre-treatment SDs
    pre_tx_sd = sapply(panel_res_heller[unit_names], function(m) m$gp_model$Y.init.sd)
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
saveRDS(heller_by_state_cum, "results/heller_by_state_cum.rds")

heller_by_state_plot <- heller_by_state_cum %>%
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

## Figure 4
p_fig4 <- arrangeGrob(panel_tag(heller_by_state_plot, "A"),
                      panel_tag(heller_by_time, "B"),
                      respect=TRUE, ncol=2)
ggsave("figures/Figure4_heller_atts.pdf", p_fig4,
       width = fig_w_full, height = fig_w_full / 2, units = "mm",
       device = cairo_pdf, bg = "white")

# Interpretation of DC's Cumulative effect
past_cum <- df_dc |> filter(date >= as.Date("2007-07-01") & date < as.Date("2007-11-01")) |>
  summarize(sum = sum(handgun_rate)) #1 year beofore, same 4-month period
heller_by_state_cum$lwr_cum[which(heller_by_state_cum$unit=="DC")]/past_cum
# how many more guns?
heller_by_state_cum$effect_cum[which(heller_by_state_cum$unit=="DC")]*tail(df_dc$population, 1)/100000

## Numbers quoted in Section 6 (cumulative four-month D.C. effect and interval).
heller_by_state_cum %>%
  filter(unit == "DC") %>%
  select(effect_cum, lwr_cum, upr_cum) %>%
  print()


## National series: fitted kernels for the theory appendix
# Fitted kernel on the national pre-treatment series, saved for some
# figures in the theory appendix (06_theory_figures.R)
df_national <- df_heller %>%
  group_by(date) %>%
  reframe(national_mean = mean(handgun_rate, na.rm = TRUE)) %>%
  arrange(date) %>%
  mutate(time_index = 1:n(), month = factor(month(date)))
saveRDS(df_national, "results/df_national.rds")

res_national <- gp_its(
  y = df_national$national_mean,
  dates = df_national$date,
  date_treat = treat_date,
  covariates = data.frame(month = df_national$month),
  mixed_data = TRUE,
  cat_columns = "month",
  kernel_type = "gaussian_periodic_linear",
  period = 12,
  interval_type = "prediction",
  verbose = FALSE
)

n_pre_national <- res_national$n_pre
X_pre_national <- cbind(time = seq_len(n_pre_national),
                        month = df_national$month[seq_len(n_pre_national)])
gp_national_gaussian <- gp_train(
  X = X_pre_national,
  Y = df_national$national_mean[seq_len(n_pre_national)],
  optimize = TRUE, scale = TRUE,
  kernel_type = "gaussian",
  mixed_data = TRUE, cat_columns = "month"
)
K_pre_heller <- list(
  combined = res_national$gp_model$K, # gaussian + periodic + linear, fitted b
  gaussian = gp_national_gaussian$K, # gaussian only, fitted b, same design
  time = seq_len(n_pre_national), # month index of the pre-treatment window
  b = c(combined = res_national$gp_model$b, gaussian = gp_national_gaussian$b),
  n_pre = n_pre_national
)
saveRDS(K_pre_heller, "results/K_pre_heller.rds")

message("02_heller_main.R: done.")
