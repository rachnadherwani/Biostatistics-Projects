Survival in Advanced Lung Cancer: Kaplan-Meier and Cox Regression
================

- [Question](#question)
- [Data](#data)
- [1. Data preparation](#1-data-preparation)
- [2. Kaplan-Meier survival by sex](#2-kaplan-meier-survival-by-sex)
- [3. Cox proportional hazards model](#3-cox-proportional-hazards-model)
- [4. Checking the proportional hazards
  assumption](#4-checking-the-proportional-hazards-assumption)
- [5. Interpretation](#5-interpretation)

## Question

Among patients with advanced lung cancer, does survival differ by sex,
and does that difference hold after accounting for age, physician-rated
performance status (ECOG) and weight loss?

## Data

The `lung` dataset from the R **survival** package: 228 patients with
advanced lung cancer from the North Central Cancer Treatment Group
(NCCTG).

> Loprinzi CL, Laurie JA, Wieand HS, et al. Prospective evaluation of
> prognostic variables from patient-completed questionnaires. *Journal
> of Clinical Oncology.* 1994;12(3):601-607.

``` r
library(survival)
library(dplyr)
library(ggplot2)
library(broom)
```

## 1. Data preparation

``` r
dat <- survival::lung %>%
  mutate(
    event = as.integer(status == 2),                      # 1 = died, 0 = censored
    sex   = factor(sex, levels = c(1, 2), labels = c("Male", "Female")),
    ecog  = factor(ph.ecog),
    months = time / 30.4375                               # days -> months
  )

# ECOG 3 has a single patient; combine with ECOG 2 so the model is estimable
dat <- dat %>% mutate(ecog_grp = factor(ifelse(ph.ecog >= 2, "2-3", as.character(ph.ecog)),
                                        levels = c("0", "1", "2-3")))

dat %>%
  group_by(sex) %>%
  summarise(n = n(),
            deaths = sum(event),
            median_age = median(age),
            pct_ecog_2plus = round(100 * mean(ph.ecog >= 2, na.rm = TRUE), 1))
```

    ## # A tibble: 2 x 5
    ##   sex        n deaths median_age pct_ecog_2plus
    ##   <fct>  <int>  <int>      <dbl>          <dbl>
    ## 1 Male     138    112         64           21.9
    ## 2 Female    90     53         61           23.3

## 2. Kaplan-Meier survival by sex

``` r
km <- survfit(Surv(months, event) ~ sex, data = dat)
km
```

    ## Call: survfit(formula = Surv(months, event) ~ sex, data = dat)
    ## 
    ##              n events median 0.95LCL 0.95UCL
    ## sex=Male   138    112   8.87    6.97    10.2
    ## sex=Female  90     53  14.00   11.43    18.1

``` r
s <- summary(km, times = c(6, 12))
data.frame(sex = sub("sex=", "", s$strata), month = s$time,
           survival = round(s$surv, 2), lower = round(s$lower, 2), upper = round(s$upper, 2))
```

    ##      sex month survival lower upper
    ## 1   Male     6     0.63  0.55  0.72
    ## 2   Male    12     0.34  0.26  0.43
    ## 3 Female     6     0.83  0.76  0.91
    ## 4 Female    12     0.53  0.42  0.66

``` r
km_df <- tidy(km) %>% mutate(strata = sub("sex=", "", strata))

ggplot(km_df, aes(time, estimate, colour = strata, fill = strata)) +
  geom_step(linewidth = 0.8) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.15, colour = NA,
              stat = "identity", outline.type = "full") +
  geom_point(data = filter(km_df, n.censor > 0), shape = 3, size = 1.5) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Months since enrollment", y = "Survival probability",
       colour = NULL, fill = NULL,
       title = "Kaplan-Meier survival by sex",
       subtitle = "Shaded bands are 95% confidence intervals; + marks censored patients") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")
```

![](figures/km-plot-1.png)<!-- -->

Log-rank test for a difference between the curves:

``` r
survdiff(Surv(months, event) ~ sex, data = dat)
```

    ## Call:
    ## survdiff(formula = Surv(months, event) ~ sex, data = dat)
    ## 
    ##              N Observed Expected (O-E)^2/E (O-E)^2/V
    ## sex=Male   138      112     91.6      4.55      10.3
    ## sex=Female  90       53     73.4      5.68      10.3
    ## 
    ##  Chisq= 10.3  on 1 degrees of freedom, p= 0.001

## 3. Cox proportional hazards model

``` r
cc <- dat %>% filter(!is.na(ecog_grp), !is.na(wt.loss))   # complete cases
nrow(cc)
```

    ## [1] 213

``` r
cox_crude <- coxph(Surv(months, event) ~ sex, data = cc)
cox_adj   <- coxph(Surv(months, event) ~ sex + age + ecog_grp + wt.loss, data = cc)

hr_table <- bind_rows(
  tidy(cox_crude, exponentiate = TRUE, conf.int = TRUE) %>% mutate(model = "Crude"),
  tidy(cox_adj,   exponentiate = TRUE, conf.int = TRUE) %>% mutate(model = "Adjusted")
) %>%
  transmute(model, term,
            HR = round(estimate, 2),
            `95% CI` = sprintf("%.2f to %.2f", conf.low, conf.high),
            p = signif(p.value, 2))
knitr::kable(hr_table)
```

| model    | term        |   HR | 95% CI       |       p |
|:---------|:------------|-----:|:-------------|--------:|
| Crude    | sexFemale   | 0.59 | 0.42 to 0.83 | 2.2e-03 |
| Adjusted | sexFemale   | 0.55 | 0.39 to 0.78 | 8.0e-04 |
| Adjusted | age         | 1.01 | 0.99 to 1.03 | 1.7e-01 |
| Adjusted | ecog_grp1   | 1.58 | 1.05 to 2.38 | 2.8e-02 |
| Adjusted | ecog_grp2-3 | 2.77 | 1.69 to 4.53 | 5.2e-05 |
| Adjusted | wt.loss     | 0.99 | 0.98 to 1.00 | 1.8e-01 |

``` r
tidy(cox_adj, exponentiate = TRUE, conf.int = TRUE) %>%
  mutate(term = recode(term,
                       sexFemale = "Female (vs male)",
                       age = "Age (per year)",
                       ecog_grp1 = "ECOG 1 (vs 0)",
                       `ecog_grp2-3` = "ECOG 2-3 (vs 0)",
                       wt.loss = "Weight loss (per lb)")) %>%
  ggplot(aes(estimate, reorder(term, estimate))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
  geom_point(size = 2.5, colour = "#2b6cb0") +
  scale_x_log10() +
  labs(x = "Adjusted hazard ratio (log scale, 95% CI)", y = NULL,
       title = "Adjusted Cox model") +
  theme_minimal(base_size = 12)
```

![](figures/forest-plot-1.png)<!-- -->

## 4. Checking the proportional hazards assumption

Scaled Schoenfeld residuals: a small p-value would suggest the hazard
ratio for that covariate changes over time.

``` r
ph <- cox.zph(cox_adj)
ph
```

    ##           chisq df     p
    ## sex      2.9409  1 0.086
    ## age      0.4472  1 0.504
    ## ecog_grp 2.5359  2 0.281
    ## wt.loss  0.0621  1 0.803
    ## GLOBAL   5.4882  5 0.359

``` r
plot(ph[1], resid = TRUE, se = TRUE, main = "Schoenfeld residuals: sex")
abline(h = coef(cox_adj)["sexFemale"], col = "red", lty = 2)
```

![](figures/ph-plot-1.png)<!-- -->

## 5. Interpretation

- Median survival was **8.9 months for men** and **14 months for
  women**, and the log-rank test showed the curves differ.
- After adjusting for age, ECOG performance status and weight loss,
  women had a hazard of death about **45% lower** than men (HR 0.55, 95%
  CI 0.39 to 0.78).
- Performance status was the strongest prognostic factor: ECOG 2-3 vs 0,
  HR 2.77 (95% CI 1.69 to 4.53).
- The global Schoenfeld test did not show a clear violation of
  proportional hazards (p = 0.36). The test for sex alone was borderline
  (p = 0.086), so the sex effect may weaken over follow-up; a
  time-varying coefficient would be a sensible sensitivity analysis.

**Limitations:** complete-case analysis (patients missing ECOG or weight
loss were dropped), a modest sample from one cooperative group, and no
treatment information in the dataset.

``` r
sessionInfo()
```

    ## R version 4.3.3 (2024-02-29)
    ## Platform: x86_64-pc-linux-gnu (64-bit)
    ## Running under: Ubuntu 24.04.5 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.0 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.0
    ## 
    ## locale:
    ## [1] C
    ## 
    ## time zone: Etc/UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ## [1] broom_1.0.5    ggplot2_3.4.4  dplyr_1.1.4    survival_3.5-8
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] Matrix_1.6-5     gtable_0.3.4     highr_0.10       compiler_4.3.3  
    ##  [5] tidyselect_1.2.0 tidyr_1.3.1      splines_4.3.3    scales_1.3.0    
    ##  [9] yaml_2.3.8       fastmap_1.1.1    lattice_0.22-5   R6_2.5.1        
    ## [13] labeling_0.4.3   generics_0.1.3   knitr_1.45       backports_1.4.1 
    ## [17] tibble_3.2.1     munsell_0.5.0    pillar_1.9.0     rlang_1.1.3     
    ## [21] utf8_1.2.4       xfun_0.41        cli_3.6.2        withr_2.5.0     
    ## [25] magrittr_2.0.3   digest_0.6.34    grid_4.3.3       lifecycle_1.0.4 
    ## [29] vctrs_0.6.5      evaluate_0.23    glue_1.7.0       farver_2.1.1    
    ## [33] fansi_1.0.5      colorspace_2.1-0 rmarkdown_2.25   purrr_1.0.2     
    ## [37] ellipsis_0.3.2   tools_4.3.3      pkgconfig_2.0.3  htmltools_0.5.7
