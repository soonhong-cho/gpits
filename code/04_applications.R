## =============================================================================
##  04_applications.R
##  Additional empirical examples (Supplementary Material D):
##    All-Women Police Stations in Haryana (Jassal 2020) and
##    the Russian invasion of Ukraine (Damann, Kim, and Tavits 2024).
## =============================================================================
# library
suppressPackageStartupMessages({
  library(gpss)
  library(tidyverse)
  library(grid)
  library(gridExtra)
  library(sandwich)
  library(lmtest)
})
source("code/00_its_helpers.R")

fig_w_full <- 159   # mm

## data
jassal_data <- readRDS("results/df_jassal.rds")
df_jassal   <- jassal_data$df_jassal
df_jassal2  <- jassal_data$df_jassal_sps
jassal_treat_date <- jassal_data$treat_date

ukraine_data <- readRDS("results/df_ukraine.rds")
df_ukraine   <- ukraine_data$df_ukraine
ukraine_treat_date <- ukraine_data$treat_date

## 1. All-Women Police Stations (Jassal 2020)
# Jassal data
jassal_all <- gp_its(y=df_jassal$rate,
                 dates=df_jassal$date,
                 date_treat=jassal_treat_date,
                 covariates = data.frame(day = df_jassal$day),
                 mixed_data = TRUE,
                 cat_columns = "day",
                 kernel_type = "gaussian_periodic_linear",
                 period = 7,
                 interval_type = "prediction",
                 placebo_check = TRUE,
                 placebo_periods = 60,
                 verbose = FALSE)
jassal_sps <- gp_its(y=df_jassal2$rate,
                     dates=df_jassal2$date,
                     date_treat=jassal_treat_date,
                     covariates = data.frame(day = df_jassal2$day),
                     mixed_data = TRUE,
                     cat_columns = "day",
                     kernel_type = "gaussian_periodic_linear",
                     period = 7,
                     interval_type = "prediction",
                     placebo_check = TRUE,
                     placebo_periods = 60,
                     verbose = FALSE)
saveRDS(list(jassal_all = jassal_all, jassal_sps = jassal_sps), "results/jassal_fits.rds")

## Placebo coverage rate at standard stations
mean(jassal_sps$placebo_estimates$cover)
# Average
jassal_ate <- round(rbind(c(ate=tail(jassal_all$estimates$tau_avg, 1),
                            lwr=tail(jassal_all$ci$tau_avg_lwr, 1),
                            upr=tail(jassal_all$ci$tau_avg_upr, 1)),
                          c(ate=tail(jassal_sps$estimates$tau_avg, 1),
                            lwr=tail(jassal_sps$ci$tau_avg_lwr, 1),
                            upr=tail(jassal_sps$ci$tau_avg_upr, 1))), 3)
print(jassal_ate)
y_pre_sps <- jassal_sps$y[seq_len(jassal_sps$n_pre)]
abs(tail(jassal_sps$ci$tau_avg_upr,1))/mean(y_pre_sps) #conservative ratio

## Figure D.2
plot_jassal <-
  arrangeGrob(plot(jassal_all)$plot_pointwise +
                 annotate("text", x = 32, y = 0.13, size = 3,
                          label = paste0("Avg Daily Effect:\n", jassal_ate[1,"ate"],
                                         " [", jassal_ate[1,"lwr"], ", ",
                                         jassal_ate[1,"upr"], "]")) +
                 lims(y=c(-0.15, 0.15)) +
                 scale_x_continuous(breaks=seq(-60, 60, 20)) +
                 labs(x="Day Since Introduction of AWPS", y=NULL, title="All Police Stations (SPS+AWPS)") +
                 theme_bw(base_size = 9) +
                 theme(plot.title = element_text(hjust = 0.5)),
               plot(jassal_sps)$plot_pointwise +
                 annotate("text", x = 32, y = 0.13, size = 3,
                          label = paste0("Avg Daily Effect:\n", jassal_ate[2,"ate"],
                                         " [", jassal_ate[2,"lwr"], ", ",
                                         jassal_ate[2,"upr"], "]")) +
                 lims(y=c(-0.15, 0.15)) +
                 scale_x_continuous(breaks=seq(-60, 60, 20)) +
                 labs(x="Day Since Introduction of AWPS", y=NULL, title="Standard Police Stations (SPS)") +
                 theme_bw(base_size = 9) +
                 theme(plot.title = element_text(hjust = 0.5)),
               respect=TRUE, ncol=2,
               left="Effect of AWPS on Gendered Crime")
ggsave("figures/FigureD2_plot_jassal.pdf", plot_jassal,
       width = fig_w_full, height = fig_w_full / 2, units = "mm",
       device = cairo_pdf, bg = "white")


## Placebo comparison against segmented regression (Figure E.3)
jassal_placeb60 <- jassal_all

df_jassal <- df_jassal %>% mutate(time_index = 1:n())
actual_treatment <- jassal_treat_date
seg_linear_jassal <- run_segmented_placebo(df_jassal, actual_treatment, "rate",
                                           period_before = 60, polynomial = "linear", time_factor = "day")
seg_quadratic_jassal <- run_segmented_placebo(df_jassal, actual_treatment,  "rate",
                                              period_before = 60, polynomial = "quadratic", time_factor = "day")
seg_cubic_jassal <-run_segmented_placebo(df_jassal, actual_treatment,  "rate",
                                         period_before = 60, polynomial = "cubic", time_factor = "day")

# Combine results
all_results_jassal <- bind_rows(
  seg_linear_jassal %>% mutate(method = "Segmented Linear"),
  seg_quadratic_jassal %>% mutate(method = "Segmented Quadratic"),
  seg_cubic_jassal %>% mutate(method = "Segmented Cubic")
) %>%
  mutate(time_since_treat = as.numeric(date - actual_treatment)) %>%
  dplyr::select(-date)

all_results_jassal <- bind_rows(all_results_jassal,
                                jassal_placeb60$placebo_estimates %>%
                                  mutate(time = as.numeric(jassal_placeb60$dates[time_id] -
                                                             actual_treatment)) %>%
                                  rename(time_since_treat = time, estimate = tau, #se = se,
                                         lwr = ci_lwr, upr = ci_upr) %>%
                                  mutate(method = "GP", sig = abs(estimate/se) > 1.96) %>%
                                  dplyr::select(names(all_results_jassal))) %>%
  mutate(method = factor(method, levels = c("Segmented Linear", "Segmented Quadratic",
                                            "Segmented Cubic", "GP")))
## Coverage counts quoted in Supplementary Material E.1
all_results_jassal %>% group_by(method) %>% reframe(sig = 60-sum(sig)) %>% print()

jassal_placebo_comparison <- ggplot(all_results_jassal, aes(x = time_since_treat)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "#4671D5", alpha = 0.3) +
  geom_line(aes(y = estimate), color = "black", linewidth = 0.6) +
  geom_point(aes(y = estimate, color = sig), size = 0.8) +
  facet_wrap(~ method, ncol = 2) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red"),
                     labels = c("Interval Contains Zero", "Not"),
                     name = "") +
  scale_x_continuous(breaks=seq(-90, 0, 10)) +
  labs(title = "", x = "Time Since Treatment", y = "Estimate") +
  theme_bw() +
  theme(strip.text = element_text(face = "bold", size = 10),
        plot.title = element_text(hjust = 0.5),
        legend.position = "bottom",
        panel.spacing = unit(1, "lines"))
ggsave("figures/FigureE3_jassal_placebo_comparison.pdf", jassal_placebo_comparison,
       width = fig_w_full, height = fig_w_full*(4/5), units = "mm",
       device = cairo_pdf, bg = "white")



## 2. Russian invasion of Ukraine (Damann, Kim, and Tavits 2024)
panel_res_ukraine <- fit_panel_gp_its(
  df = df_ukraine,
  unit_col = "id",
  y_col = "num.post",
  date_col = "date",
  date_treat = ukraine_treat_date,
  covariate_cols = "day",
  cat_columns = "day",
  kernel_type = "gaussian_periodic_linear",
  interval_type = "prediction",
  period = 7,
  placebo_check = TRUE,
  verbose = FALSE
)
saveRDS(panel_res_ukraine, "results/panel_res_ukraine.rds")

woman_id <- df_ukraine %>% filter(woman==1) %>% distinct(id) %>% pull()
panel_res_ukraine_women <- panel_res_ukraine[names(panel_res_ukraine) %in% woman_id]
panel_res_ukraine_men <- panel_res_ukraine[!names(panel_res_ukraine) %in% woman_id]

agg_ukraine_women <- aggregate_gp_its(gp_its_list = panel_res_ukraine_women,
                                      unit_names = names(panel_res_ukraine_women), verbose = FALSE)
agg_ukraine_men <- aggregate_gp_its(gp_its_list = panel_res_ukraine_men,
                                    unit_names = names(panel_res_ukraine_men), verbose = FALSE)
saveRDS(list(women = agg_ukraine_women, men = agg_ukraine_men), "results/agg_ukraine.rds")

##weak sign of pre-trend?
plot_ukraine_women <- aggregate_plots(agg_ukraine_women$ATE_s, agg_ukraine_women$ATE_i,
                                      length(panel_res_ukraine_women),
                                      placebo_ATE_s = agg_ukraine_women$placebo_ATE_s)$pointwise +
  labs(title="Women Politicians", x="Day Since Russian invasion of Ukraine",
       y="Average Number of Posts") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(hjust = 0.5))

plot_ukraine_men <- aggregate_plots(agg_ukraine_men$ATE_s, agg_ukraine_men$ATE_i,
                                    length(panel_res_ukraine_men),
                                    placebo_ATE_s = agg_ukraine_men$placebo_ATE_s)$pointwise +
  labs(title="Men Politicians", x="Day Since Russian invasion of Ukraine",
       y="Average Number of Posts") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(hjust = 0.5))

ukraine_plots_effect <- arrangeGrob(plot_ukraine_women, plot_ukraine_men, respect=TRUE, ncol=2)
ggsave("figures/FigureD4_ukraine_effect.pdf", ukraine_plots_effect,
       width = fig_w_full, height = fig_w_full / 2, units = "mm",
       device = cairo_pdf, bg = "white")

message("04_applications.R: done.")
