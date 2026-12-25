Alcohol, Tobacco and Esophageal Cancer: A Case-Control Analysis
================

- [Question](#question)
- [Data](#data)
- [1. Data preparation](#1-data-preparation)
- [2. Crude odds ratios by alcohol
  group](#2-crude-odds-ratios-by-alcohol-group)
- [3. Logistic regression](#3-logistic-regression)
- [4. Dose-response (trend) test](#4-dose-response-trend-test)
- [5. Effect modification and model
  fit](#5-effect-modification-and-model-fit)
- [6. Mantel-Haenszel check](#6-mantel-haenszel-check)
- [7. Interpretation](#7-interpretation)

## Question

How strongly are alcohol and tobacco use associated with esophageal
cancer, is there a dose-response relationship, and how much does
adjusting for age and the other exposure change the estimates?

## Data

`esoph` from base R’s **datasets** package: a case-control study of
esophageal cancer in Ille-et-Vilaine, France, with 200 male cases and
775 population controls, grouped by age, daily alcohol intake and daily
tobacco use.

> Tuyns AJ, Péquignot G, Jensen OM. Le cancer de l’oesophage en
> Ille-et-Vilaine en fonction des niveaux de consommation d’alcool et de
> tabac. *Bull Cancer.* 1977;64:45-60.
>
> Breslow NE, Day NE. *Statistical Methods in Cancer Research. Volume 1:
> The Analysis of Case-Control Studies.* IARC Scientific Publications
> No. 32. Lyon: IARC; 1980.

``` r
library(dplyr)
library(tidyr)
library(ggplot2)
library(broom)
```

## 1. Data preparation

The data are grouped: each row is one age-alcohol-tobacco cell with
counts of cases and controls. Factors are converted to unordered so that
each level gets its own odds ratio against the lowest category.

``` r
dat <- datasets::esoph %>%
  mutate(across(c(agegp, alcgp, tobgp), ~ factor(.x, ordered = FALSE)),
         alc_score = as.integer(alcgp) - 1,    # 0, 1, 2, 3 for trend tests
         tob_score = as.integer(tobgp) - 1)

c(cases = sum(dat$ncases), controls = sum(dat$ncontrols))
```

    ##    cases controls 
    ##      200      775

## 2. Crude odds ratios by alcohol group

``` r
crude <- dat %>%
  group_by(alcgp) %>%
  summarise(cases = sum(ncases), controls = sum(ncontrols)) %>%
  mutate(odds = cases / controls,
         OR = odds / first(odds))
crude
```

    ## # A tibble: 4 x 5
    ##   alcgp     cases controls   odds    OR
    ##   <fct>     <dbl>    <dbl>  <dbl> <dbl>
    ## 1 0-39g/day    29      386 0.0751  1   
    ## 2 40-79        75      280 0.268   3.57
    ## 3 80-119       51       87 0.586   7.80
    ## 4 120+         45       22 2.05   27.2

``` r
dat %>%
  group_by(alcgp, tobgp) %>%
  summarise(cases = sum(ncases), controls = sum(ncontrols), .groups = "drop") %>%
  mutate(pct_cases = cases / (cases + controls)) %>%
  ggplot(aes(alcgp, tobgp, fill = pct_cases)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%d/%d", cases, cases + controls)), size = 3.5) +
  scale_fill_gradient(low = "#ebf4ff", high = "#c53030", labels = scales::percent) +
  labs(x = "Alcohol (g/day)", y = "Tobacco (g/day)", fill = "Share\nwho are cases",
       title = "Cases out of all participants in each exposure cell") +
  theme_minimal(base_size = 12)
```

![](figures/crude-plot-1.png)<!-- -->

## 3. Logistic regression

Grouped binomial logistic regression with `cbind(cases, controls)` as
the outcome. In a case-control design the exponentiated coefficients
estimate odds ratios; the intercept is not interpretable because the
case-to-control ratio was fixed by design.

``` r
m_crude <- glm(cbind(ncases, ncontrols) ~ alcgp, family = binomial, data = dat)
m_age   <- glm(cbind(ncases, ncontrols) ~ agegp + alcgp, family = binomial, data = dat)
m_full  <- glm(cbind(ncases, ncontrols) ~ agegp + alcgp + tobgp, family = binomial, data = dat)

or_tab <- function(m, label) {
  tidy(m, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(grepl("alcgp|tobgp", term)) %>%
    transmute(model = label, term, OR = estimate, lower = conf.low, upper = conf.high)
}

ors <- bind_rows(or_tab(m_crude, "Crude"),
                 or_tab(m_age, "Age-adjusted"),
                 or_tab(m_full, "Age + other exposure"))

ors %>%
  mutate(`OR (95% CI)` = sprintf("%.1f (%.1f to %.1f)", OR, lower, upper)) %>%
  select(model, term, `OR (95% CI)`) %>%
  pivot_wider(names_from = model, values_from = `OR (95% CI)`) %>%
  knitr::kable()
```

| term        | Crude               | Age-adjusted        | Age + other exposure |
|:------------|:--------------------|:--------------------|:---------------------|
| alcgp40-79  | 3.6 (2.3 to 5.7)    | 4.2 (2.6 to 6.9)    | 4.2 (2.6 to 6.9)     |
| alcgp80-119 | 7.8 (4.7 to 13.2)   | 7.4 (4.4 to 13.0)   | 7.2 (4.2 to 12.8)    |
| alcgp120+   | 27.2 (14.7 to 52.3) | 39.6 (19.4 to 85.3) | 36.7 (17.7 to 80.4)  |
| tobgp10-19  | NA                  | NA                  | 1.5 (1.0 to 2.4)     |
| tobgp20-29  | NA                  | NA                  | 1.7 (1.0 to 2.8)     |
| tobgp30+    | NA                  | NA                  | 5.2 (2.6 to 10.2)    |

``` r
ors %>%
  filter(model == "Age + other exposure") %>%
  mutate(exposure = ifelse(grepl("alc", term), "Alcohol (g/day, vs 0-39)",
                           "Tobacco (g/day, vs 0-9)"),
         level = sub("alcgp|tobgp", "", term),
         level = factor(level, levels = unique(level))) %>%
  ggplot(aes(OR, level)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2) +
  geom_point(size = 2.5, colour = "#2b6cb0") +
  scale_x_log10() +
  facet_wrap(~ exposure, ncol = 1, scales = "free_y") +
  labs(x = "Adjusted odds ratio (log scale, 95% CI)", y = NULL,
       title = "Mutually adjusted odds ratios, also adjusted for age") +
  theme_minimal(base_size = 12)
```

![](figures/or-plot-1.png)<!-- -->

## 4. Dose-response (trend) test

Replacing the categories with ordinal scores tests for a linear trend in
the log odds.

``` r
m_trend <- glm(cbind(ncases, ncontrols) ~ agegp + alc_score + tob_score,
               family = binomial, data = dat)
tidy(m_trend, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(term %in% c("alc_score", "tob_score")) %>%
  mutate(across(where(is.numeric), ~ signif(.x, 3)))
```

    ## # A tibble: 2 x 7
    ##   term      estimate std.error statistic  p.value conf.low conf.high
    ##   <chr>        <dbl>     <dbl>     <dbl>    <dbl>    <dbl>     <dbl>
    ## 1 alc_score     2.91    0.105      10.2  2.55e-24     2.38      3.59
    ## 2 tob_score     1.55    0.0962      4.57 4.93e- 6     1.29      1.88

## 5. Effect modification and model fit

Does the effect of alcohol depend on tobacco? A likelihood ratio test
compares the model with and without an alcohol-by-tobacco interaction
(using the trend scores to save degrees of freedom).

``` r
m_int <- glm(cbind(ncases, ncontrols) ~ agegp + alc_score * tob_score,
             family = binomial, data = dat)
anova(m_trend, m_int, test = "LRT")
```

    ## Analysis of Deviance Table
    ## 
    ## Model 1: cbind(ncases, ncontrols) ~ agegp + alc_score + tob_score
    ## Model 2: cbind(ncases, ncontrols) ~ agegp + alc_score * tob_score
    ##   Resid. Df Resid. Dev Df Deviance Pr(>Chi)
    ## 1        80     91.121                     
    ## 2        79     90.034  1   1.0865   0.2973

Goodness of fit of the main-effects model (residual deviance against its
degrees of freedom):

``` r
c(deviance = deviance(m_full), df = df.residual(m_full),
  p = pchisq(deviance(m_full), df.residual(m_full), lower.tail = FALSE))
```

    ##   deviance         df          p 
    ## 82.3368725 76.0000000  0.2897545

## 6. Mantel-Haenszel check

A stratified (non-model) estimate for heavy drinking (80+ g/day) versus
lighter drinking, pooled across age groups, as a check on the
regression.

``` r
tab <- dat %>%
  mutate(heavy = ifelse(alc_score >= 2, "80+", "<80")) %>%
  group_by(agegp, heavy) %>%
  summarise(cases = sum(ncases), controls = sum(ncontrols), .groups = "drop") %>%
  pivot_longer(c(cases, controls), names_to = "status", values_to = "n") %>%
  mutate(heavy = factor(heavy, levels = c("80+", "<80")),
         status = factor(status, levels = c("cases", "controls")))

arr <- xtabs(n ~ heavy + status + agegp, data = tab)
# drop age strata with no cases (they carry no information)
arr <- arr[, , apply(arr, 3, function(s) sum(s[, "cases"]) > 0)]
mantelhaen.test(arr)
```

    ## 
    ##  Mantel-Haenszel chi-squared test with continuity correction
    ## 
    ## data:  arr
    ## Mantel-Haenszel X-squared = 83.215, df = 1, p-value < 2.2e-16
    ## alternative hypothesis: true common odds ratio is not equal to 1
    ## 95 percent confidence interval:
    ##  3.562131 7.467743
    ## sample estimates:
    ## common odds ratio 
    ##          5.157623

## 7. Interpretation

- Both exposures show strong, graded associations with esophageal
  cancer.
- Compared with drinking under 40 g/day, drinking **120+ g/day** carried
  an odds ratio of **36.7** (95% CI 17.7 to 80.4), adjusted for age and
  tobacco.
- Smoking **30+ g/day** vs under 10 g/day: OR **5.2** (2.6 to 10.2),
  adjusted for age and alcohol.
- Each step up in alcohol category multiplied the odds by about 2.9, and
  each tobacco step by about 1.6.
- A model-free Mantel-Haenszel check, pooling across age groups, gave an
  OR of 5.2 for drinking 80+ g/day vs less than 80 g/day, which tells
  the same story as the regression.
- There was no strong evidence that the effect of alcohol differs by
  tobacco level on the multiplicative scale.

**Limitations:** case-control data give odds ratios, not risks; exposure
is self-reported and grouped; all participants are men from one region;
tobacco and alcohol categories are broad, so residual confounding within
categories is possible.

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
    ## [1] broom_1.0.5   ggplot2_3.4.4 tidyr_1.3.1   dplyr_1.1.4  
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] gtable_0.3.4     compiler_4.3.3   highr_0.10       tidyselect_1.2.0
    ##  [5] scales_1.3.0     yaml_2.3.8       fastmap_1.1.1    R6_2.5.1        
    ##  [9] labeling_0.4.3   generics_0.1.3   knitr_1.45       MASS_7.3-60.0.1 
    ## [13] backports_1.4.1  tibble_3.2.1     munsell_0.5.0    pillar_1.9.0    
    ## [17] rlang_1.1.3      utf8_1.2.4       xfun_0.41        cli_3.6.2       
    ## [21] withr_2.5.0      magrittr_2.0.3   digest_0.6.34    grid_4.3.3      
    ## [25] lifecycle_1.0.4  vctrs_0.6.5      evaluate_0.23    glue_1.7.0      
    ## [29] farver_2.1.1     fansi_1.0.5      colorspace_2.1-0 rmarkdown_2.25  
    ## [33] purrr_1.0.2      tools_4.3.3      pkgconfig_2.0.3  ellipsis_0.3.2  
    ## [37] htmltools_0.5.7
