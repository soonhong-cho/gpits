## =============================================================================
##  01_data_prep.R
##  Reads the raw data for the three applications, builds the analysis panels,
##  saves them under results/, and draws the raw-data figures
## =============================================================================
# library
suppressPackageStartupMessages({
  library(tidyverse)
  library(grid)
  library(gridExtra)
  library(lubridate)
  library(Cairo)
})
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

## Figure size
fig_w_full <- 159 # mm

## 1. Heller example - NICS data
####### population estimate for state/year: using CENCUS data
## The census population files were assembled once and cached; the assembly
## code is kept below (commented) for provenance.
#pop_90s <- read_dta("data/census_pop/pop90s.dta") %>%
#  group_by(state, year) %>%
#  summarize(population = sum(pop))

#pop_00s <- read_excel("data/census_pop/census_pop_2000.xls", skip=9,
#                      col_names=FALSE, .name_repair = "unique_quiet") %>%
#  slice(1:51) %>%
#  select(c(3:12)) %>%
#  set_colnames(2000:2009) %>%
#  mutate(state = unique(pop_90s$state)) %>%
#  pivot_longer(cols=-state, names_to='year', values_to='population') %>%
#  mutate(year = as.numeric(year))

#pop_10s <- read_excel("data/census_pop/census_pop_2010.xlsx", skip=9,
#                      col_names=FALSE, .name_repair = "unique_quiet") %>%
#  slice(1:51) %>%
#  select(-c(1:3)) %>%
#  set_colnames(as.numeric(2010:2019)) %>%
#  mutate(state = unique(pop_90s$state)) %>%
#  pivot_longer(cols=-state, names_to='year', values_to='population') %>%
#  mutate(year = as.numeric(year))

#pop_20s <- read_excel("data/census_pop/census_pop_2020.xlsx", skip=9,
#                      col_names=FALSE, .name_repair = "unique_quiet") %>%
#  slice(1:51) %>%
#  select(-c(1:2)) %>%
#  set_colnames(as.numeric(2020:2023)) %>%
#  mutate(state = unique(pop_90s$state)) %>%
#  pivot_longer(cols=-state, names_to='year', values_to='population') %>%
#  mutate(year = as.numeric(year))
#pops <- bind_rows(pop_90s, pop_00s, pop_10s, pop_20s)
#saveRDS(pops, "data/census_pop/pops_by_state.RDS")
pops <- readRDS("data/census_pop/pops_by_state.RDS")
raw_df <- read_csv("data/nics/NICS_state_month_11.1998_1.2024.csv",
                   show_col_types = FALSE) %>%
  filter(state != "Hawaii") %>% #exclude Hawaii
  left_join(pops, by=c("state", "year")) %>% #attach state/year population
  mutate(handgun_rate = handgun / population*100000,
         longgun_rate = long_gun / population*100000,
         handgun_longgun_rate = handgun_rate + longgun_rate,
         date = as.Date(paste0(date, "-01"), origin=.Date(0)))

#state name to abbreviation
state_name_abb <- data.frame(state=c(state.name, "District of Columbia"),
                             state_abb=c(state.abb, "DC"))

heller_start_date <- as.Date("2002-07-01") # some initial months are weird
heller_end_date   <- as.Date("2008-11-01") # Obama election: November 4, 2008
heller_treat_date <- as.Date("2008-07-01") # Heller: June 26, 2008

df_heller <- raw_df %>%
  filter(!is.na(handgun_rate) & !is.na(longgun_rate) & !is.na(handgun_longgun_rate)) %>%
  mutate(after = as.factor(case_when(date < heller_treat_date ~ 0, TRUE ~ 1))) %>% #Heller ruling
  filter(date>=heller_start_date & date<heller_end_date) %>%
  mutate(year = as.factor(format(as.Date(date), "%Y")),
         month = as.factor(format(as.Date(date), "%m"))) %>%
  left_join(state_name_abb, by="state") %>%
  select(date, year, month, state, state_abb, handgun, long_gun, totals, population,
         handgun_rate, longgun_rate, handgun_longgun_rate, after)

df_national_avg <- df_heller %>%
  group_by(date, after) %>%
  summarise(national_handgun_rate = mean(handgun_rate, na.rm = TRUE),
            .groups = 'drop')

## Figure E.1: raw Heller series with the national average.
plot_raw_heller <- df_heller %>%
  ggplot(aes(x=date, y=handgun_rate, group=state)) +
  geom_line(aes(col=after), linewidth=0.1, alpha=0.8) +
  #national average
  geom_line(data = df_national_avg,
            aes(x=date, y=national_handgun_rate),
            color="black", linewidth=1.1, inherit.aes = FALSE) +
  scale_color_manual(labels=c("Pre-treatment", "Post-treatment"),
                     values=c("black", "blue")) +
  geom_vline(xintercept=heller_treat_date, linetype="dashed") +
  annotate("text", x = as.Date("2007-08-15"), y = 375,
           label = "Heller Decision\n(June 26, 2008)", size = 4) +
  labs(title="", x="",
       y="Monthly Handgun Background Checks per 100,000") +
  lims(y=c(0, 400)) +
  scale_x_date(date_labels="%b\n%Y") +
  theme_bw() +
  theme(legend.position="none", plot.title = element_text(hjust = 0.5))
ggsave("figures/FigureE1_rawdata_heller.pdf", plot_raw_heller,
       width = fig_w_full, height = fig_w_full * 5/7, units = "mm",
       device = cairo_pdf, bg = "white")

saveRDS(list(df_heller = df_heller,
             df_national_avg = df_national_avg,
             treat_date = heller_treat_date,
             start_date = heller_start_date,
             end_date = heller_end_date),
        "results/df_heller.rds")

## 2. Jassal 2020
# First-Information-Report (FIR) Dataset (police reports), region: Haryana
jassal <- read_csv("data/Jassal2020/data2_1.csv", show_col_types = FALSE) %>%
  dplyr::rename(date = system)
# Rename Sonipat's AWPS to include.
jassal$station <- plyr::revalue(jassal$station, c("WOMEN POLICE STATION"="AWPS Sonipat", "WOMEN PS KHANPUR KALAN"="AWPS Sonipat2"))
# jassal2: without All-Women Police Stationos (AWPS), i.e., only Standard Police Stations (SPS)
jassal2 <- jassal %>% filter(!grepl("WOMEN|Women", station))

# total2 represents all non-gendered crimes in Haryana from 2015-2018
total_df_jassal <- read_csv("data/Jassal2020/data2_2.csv", show_col_types = FALSE) %>%
  dplyr::rename(date = system)

# we limit post-treatment length to 3 months
jassal_end_date   <- as.Date("2015-10-27")
jassal_treat_date <- as.Date("2015-08-28")

# date-wise data frame
df_jassal <- jassal %>%
  filter(date<as.Date(jassal_end_date)) %>%
  group_by(date) %>%
  dplyr::summarise(gend_count = n()) %>%
  mutate(id_time = row_number(),
         # crime rate (based on 2011 census with no adjustment for yearly increase in population)
         rate = (gend_count/25351462)*100000,
         after = as.factor(ifelse(date >= jassal_treat_date, 1, 0))) %>%
  left_join(total_df_jassal, by="date") %>%
  mutate(rate2 = gend_count/(gend_count + count)) %>% #gender / total crimes ratio
  mutate(year = as.factor(format(as.Date(date), "%Y")),
         month = as.factor(format(as.Date(date), "%m")),
         day = weekdays(as.Date(date))) %>%
  mutate(base = jassal_treat_date) %>%
  mutate(days = as.numeric(difftime(date, base, units = c("days"))))

df_jassal2 <- jassal2 %>%
  filter(date<as.Date(jassal_end_date)) %>%
  group_by(date) %>%
  dplyr::summarise(gend_count = n()) %>%
  mutate(id_time = row_number(),
         #crime rate (based on 2011 census with no adjustment for yearly increase in population)
         rate = (gend_count/25351462)*100000,
         after = as.factor(ifelse(date >= jassal_treat_date, 1, 0))) %>%
  left_join(total_df_jassal, by="date") %>%
  mutate(rate2 = gend_count/(gend_count + count)) %>% #gender / total crimes ratio
  mutate(year = as.factor(format(as.Date(date), "%Y")),
         month = as.factor(format(as.Date(date), "%m")),
         day = weekdays(as.Date(date))) %>%
  mutate(base = jassal_treat_date) %>%
  mutate(days = as.numeric(difftime(date, base, units = c("days"))))

## Figure D.1: raw AWPS series, all stations and standard stations.
base_jassal <- function(df, title) {
  df %>%
    ggplot(aes(x = date, y = rate)) +
    geom_line(aes(col = after), linewidth = 0.3) +
    scale_color_manual(labels = c("Pre-treatment", "Post-treatment"),
                       values = c("black", "blue")) +
    geom_vline(xintercept = jassal_treat_date, linetype = "dashed") +
    annotate("text", x = as.Date("2015-07-01"), y = 0.035,
             label = "AWPS Open\n(Aug 28, 2015)", size = 3) +
    labs(title = title, x = "", y = "") +          # y title removed
    scale_x_date(date_labels = "%b\n%Y") +
    theme_bw(base_size = 10) +
    coord_cartesian(ylim = c(0.02, 0.20)) +
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5))
}
plot_raw_jassal1 <- base_jassal(df_jassal,  "All Police Stations")
plot_raw_jassal2 <- base_jassal(df_jassal2, "Standard Police Stations")

raw_data_jassal <- arrangeGrob(
  plot_raw_jassal1, plot_raw_jassal2,
  ncol = 2, respect = TRUE,
  left = textGrob("Daily Rate of Registered Gendered Crime",
                  rot = 90, gp = gpar(fontsize = 10))
)
ggsave("figures/FigureD1_rawdata_awps.pdf", raw_data_jassal,
       width = fig_w_full, height = fig_w_full / 2, units = "mm",
       device = cairo_pdf, bg = "white")

saveRDS(list(df_jassal = df_jassal,
             df_jassal_sps = df_jassal2,
             treat_date = jassal_treat_date,
             end_date = jassal_end_date),
        "results/df_jassal.rds")

## 3. Ukraine data (Damann, Kim, and Tavits 2024)
load("data/ukraine/PostUnit.Rdata")
load("data/ukraine/PoliticianDayUnit.Rdata")
ukraine_end_date   <- as.Date("2022-03-24")
ukraine_treat_date <- as.Date("2022-02-24")

politician_no_variance <- polday %>%
  filter(date<ukraine_treat_date) %>%
  group_by(id) %>%
  summarize(var0 = ifelse(var(num.post)==0, 1, 0)) %>%
  filter(var0==1) %>%
  pull(id)

df_ukraine <- polday %>%
  filter(!is.na(num.post)) %>%
  filter(!id %in% politician_no_variance) %>% #exclude politicians who never has posted
  mutate(after = as.factor(case_when(date < ukraine_treat_date ~ 0, TRUE ~ 1))) %>% #Russian invasion
  mutate(day = weekdays(as.Date(date))) %>%
  filter(date<ukraine_end_date) #limit to 1 month post
n_distinct(df_ukraine$id) # 10 politicians removed

## Figure D.3: raw Ukraine posting series
plot_raw_ukraine <- df_ukraine %>%
  ggplot(aes(x = date, y=num.post, group=id, col=after)) +
  geom_line(linewidth=0.1, alpha=0.8) +
  scale_color_manual(labels=c("Pre-treatment", "Post-treatment"),
                     values=c("black", "blue")) +
  geom_vline(xintercept=ukraine_treat_date, linetype="dashed") +
  annotate("text", x = as.Date("2022-02-05"), y = 135, size = 4,
           label = "Russian Invasion\nof Ukraine\n(Feb 24, 2022)") +
  labs(title="", x="Day",
       y=paste0("Posts per Politician (n=", n_distinct(df_ukraine$id), ")")) +
  scale_x_date(date_labels="%b\n%Y") +
  ylim(c(0, 150)) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme_bw() +
  guides(color=guide_legend(position = "inside",
                            override.aes = list(linewidth = 1))) +
  theme(plot.title = element_text(hjust = 0.5),
        legend.key.width = unit(2.5, "line"),
        legend.position.inside = c(.2, 0.9),
        legend.title = element_blank())
ggsave("figures/FigureD3_rawdata_ukraine.pdf", plot_raw_ukraine,
       width = fig_w_full, height = fig_w_full * 0.75, units = "mm",
       device = cairo_pdf, bg = "white")

saveRDS(list(df_ukraine = df_ukraine,
             treat_date = ukraine_treat_date,
             end_date = ukraine_end_date),
        "results/df_ukraine.rds")

message("01_data_prep.R: done.")
