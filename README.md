# Reproduction code for "Let Time Tell: Identification and Gaussian Process Estimation for Interrupted Time Series"
R code to reproduce every figure and every quoted number in the manuscript and
its Supplementary Material. The estimator is the gpss package (https://cran.r-project.org/web/packages/gpss/index.html); 
the scripts here contain only the paper-specific data preparation, panel utilities, diagnostics, and figure code.

## Setup

```r
# List of required CRAN packages
req_pkgs <- c("tidyverse", "gridExtra", "lubridate", "sandwich", "lmtest",
              "plyr", "remotes", "CausalImpact", "zoo", "Cairo")

# Install missing CRAN packages
new_pkgs <- req_pkgs[!(req_pkgs %in% installed.packages()[,"Package"])]
if(length(new_pkgs)) install.packages(new_pkgs)

# Install GitHub packages if missing
if(!requireNamespace("gpss", quietly = TRUE)) {
  remotes::install_github("doeun-kim/gpss")          # estimator (Rcpp; needs a C++ toolchain)
}
if(!requireNamespace("CausalArima", quietly = TRUE)) {
  remotes::install_github("FMenchetti/CausalArima")  # C-ARIMA benchmark, 05_simulations.R only
}
```
`gpss` compiles C++ kernels via Rcpp/RcppArmadillo. On macOS a Fortran
compiler may be required (https://mac.r-project.org/tools/).

## Layout

Run everything from the project root, which contains:

```
code/       the scripts below
data/       raw inputs (see "Data")
results/    intermediate .rds objects written by the scripts (created if absent)
figures/    exported figures, vector PDF (created if absent)
```

## Run order

The scripts form a linear pipeline; each reads what earlier ones saved under `results/`. 
`05_simulations.R` is independent of the empirical pipeline and can run at any time.

| Step | Script | Depends on | Produces | Estimated Runtime |
|---|---|---|---|---|
| 0 | `00_its_helpers.R` | `gpss` | functions only (sourced by 02-04) | -- |
| 1 | `01_data_prep.R` | raw data | `results/df_*.rds`; Figures E.1, D.1, D.3 | seconds |
| 2 | `02_heller_main.R` | 00, 01 | Figures 3, 4; `results/panel_res_heller.rds`, `results/K_pre_heller.rds`, ... | minutes |
| 3 | `03_heller_diagnostics.R` | 00, 01, 02 | Figures E.2, E.4, E.5, E.6, F.1, F.2 | tens of minutes (b sweep) |
| 4 | `04_applications.R` | 00, 01 | Figures D.2, D.4, E.3 | tens of minutes (Ukraine panel) |
| 5 | `05_simulations.R` | -- | Figure 2; `results/sim_samplesize_raw.rds` | hours |
| 6 | `06_theory_figures.R` | 02 | Figures B.3, B.4, B.5 | seconds |

```r
source("code/01_data_prep.R")
source("code/02_heller_main.R")
source("code/03_heller_diagnostics.R")  
source("code/04_applications.R")
source("code/05_simulations.R")      # slow; independent
source("code/06_theory_figures.R")
```

`00_its_helpers.R` is sourced inside 02-04 and need not be run on its own.

## Figure-to-script map

| Manuscript figure | File written | Script |
|---|---|---|
| Figure 1 | (TikZ, drawn in the LaTeX source) | -- |
| Figure 2 | `figures/Figure2_sim_samplesize.pdf` | `05_simulations.R` |
| Figure 3 | `figures/Figure3_heller_dc_wa.pdf` | `02_heller_main.R` |
| Figure 4 | `figures/Figure4_heller_atts.pdf` | `02_heller_main.R` |
| Figure B.1 | (TikZ, drawn in the LaTeX source) | -- |
| Figure B.2 | (drawn in the LaTeX source) | -- |
| Figure B.3 | `figures/FigureB3_scree.pdf` | `06_theory_figures.R` |
| Figure B.4 | `figures/FigureB4_source_draws.pdf` | `06_theory_figures.R` |
| Figure B.5 | `figures/FigureB5_convergence.pdf`, `figures/FigureB5_rates.pdf` | `06_theory_figures.R` |
| Figure D.1 | `figures/FigureD1_rawdata_awps.pdf` | `01_data_prep.R` |
| Figure D.2 | `figures/FigureD2_plot_jassal.pdf` | `04_applications.R` |
| Figure D.3 | `figures/FigureD3_rawdata_ukraine.pdf` | `01_data_prep.R` |
| Figure D.4 | `figures/FigureD4_ukraine_effect.pdf` | `04_applications.R` |
| Figure E.1 | `figures/FigureE1_rawdata_heller.pdf` | `01_data_prep.R` |
| Figure E.2 | `figures/FigureE2_heller_placebo_comparison.pdf` | `03_heller_diagnostics.R` |
| Figure E.3 | `figures/FigureE3_jassal_placebo_comparison.pdf` | `04_applications.R` |
| Figure E.4 | `figures/FigureE4_heller_cumulative.pdf` | `03_heller_diagnostics.R` |
| Figure E.5 | `figures/FigureE5_residuals_heller.pdf` | `03_heller_diagnostics.R` |
| Figure E.6 | `figures/FigureE6_heller_atts_longgun.pdf` | `03_heller_diagnostics.R` |
| Figure F.1 | `figures/FigureF1_sense_b_combined.pdf` | `03_heller_diagnostics.R` |
| Figure F.2 | `figures/FigureF2_sens_b_state.pdf` | `03_heller_diagnostics.R` |

Numbers quoted in the text (D.C. cumulative effect and interval, placebo exclusion rates, long-gun placebo effect, 
AWPS effect and conservative ratio, Figure B.3 caption values, etc.) are printed to the console by the
script that produces the corresponding figure.

## Data

| Application | Files | Source |
|---|---|---|
| Heller (Section 6) | `data/nics/NICS_state_month_11.1998_1.2024.csv`, `data/census_pop/pops_by_state.RDS` | FBI NICS monthly state counts; U.S. Census intercensal population estimates (assembly code kept, commented, in 01_data_prep.R) |
| All-Women Police Stations (D.1) | `data/Jassal2020/data2_1.csv`, `data/Jassal2020/data2_2.csv` | Jassal (2020) replication archive (https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/VRH8ND). Download specifically data2_1.csv and data2_2.csv. |
| Ukraine (D.2) | `data/ukraine/PostUnit.Rdata`, `data/ukraine/PoliticianDayUnit.Rdata` | Damann, Kim, and Tavits (2024) replication archive (https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/KT7BWM). Download specifically PostUnit.Rdata and PoliticianDayUnit.Rdata |

## Figure export conventions

All figures are exported with `ggsave(..., device = cairo_pdf, units = "mm")` at the A4 text width (159 mm, 1-inch margins). 
Figures 3 and 4 carry panel letters (A-D and A-B) on the exported file.

## Session information (verification environment)

R version 4.4.3 (2025-02-28); Platform: x86_64-apple-darwin20 (macOS Sequoia 15.7.7).
Core packages: gpss 1.0.3, tidyverse 2.0.0, CausalImpact 1.4.1, CausalArima 0.1.0, sandwich 3.1-1, lmtest 0.9-40.
