library(dplyr)
library(knitr)
library(kableExtra)

perf_table <- res_cenet$metrics %>%
  mutate(
    `R2_OS (%)` = 100 * R2_OS
  ) %>%
  transmute(
    Model                     = model,
    `Obs (OOS)`               = n_oos,
    `R2_OS (%)`               = `R2_OS (%)`,
    `Clark–West t`            = cw_t,
    `Clark–West p`            = cw_p,
    `Avg. nnz`                = avg_nnz,
    `HLN t: f encompasses mean`   = hln_encomp_mean_t,
    `HLN p: f encompasses mean`   = hln_encomp_mean_p,
    `HLN t: mean encompasses f`   = hln_mean_encomp_t,
    `HLN p: mean encompasses f`   = hln_mean_encomp_p
  ) %>%
  mutate(across(where(is.numeric), ~round(., 3)))

# Console view
perf_table

# LaTeX table for thesis
perf_table %>%
  kable(format = "latex", booktabs = TRUE,
        caption = "Out-of-sample performance: C-ENet vs equal-weight combination (Germany)") %>%
  kable_styling(full_width = FALSE, position = "center")

nnz_stats <- res_cenet$panel %>%
  summarise(
    mean_nnz   = mean(nnz),
    median_nnz = median(nnz),
    sd_nnz     = sd(nnz),
    min_nnz    = min(nnz),
    max_nnz    = max(nnz)
  ) %>%
  mutate(across(everything(), ~round(., 2)))

nnz_stats

nnz_stats %>%
  kable(format = "latex", booktabs = TRUE,
        caption = "Descriptive statistics for number of selected forecasts (nnz) in C-ENet") %>%
  kable_styling(full_width = FALSE, position = "center")
