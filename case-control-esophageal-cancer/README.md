# Alcohol, Tobacco and Esophageal Cancer: Case-Control Analysis (R)

Measures of association, confounding, dose-response and effect modification in a classic
case-control study, using grouped logistic regression and Mantel-Haenszel methods.

**Full report with code and output:** [analysis.md](analysis.md)

![Adjusted odds ratios](figures/or-plot-1.png)

## Question

How strongly are alcohol and tobacco use associated with esophageal cancer, is there a
dose-response relationship, and how do the estimates change after adjusting for age and
for the other exposure?

## Data

`esoph` from base R's **datasets** package: the Ille-et-Vilaine (France) case-control
study, 200 male cases and 775 population controls, grouped by age, alcohol and tobacco.

> Tuyns AJ, Péquignot G, Jensen OM. Le cancer de l'oesophage en Ille-et-Vilaine en fonction
> des niveaux de consommation d'alcool et de tabac. *Bull Cancer.* 1977;64:45-60.
>
> Breslow NE, Day NE. *Statistical Methods in Cancer Research, Vol. 1: The Analysis of
> Case-Control Studies.* IARC Scientific Publications No. 32. Lyon: IARC; 1980.

## Methods

- Crude odds ratios from collapsed 2xK tables
- Grouped binomial logistic regression: crude, age-adjusted, and mutually adjusted models
- Trend tests using ordinal exposure scores
- Likelihood ratio test for an alcohol-by-tobacco interaction
- Deviance goodness-of-fit test
- Mantel-Haenszel age-stratified odds ratio as a model-free check

## Key results

![Crude odds ratios by exposure level](figures/crude-plot-1.png)

Odds ratios adjusted for age and the other exposure:

| Exposure | OR (95% CI) |
|---|---|
| Alcohol 40-79 g/day vs 0-39 | 4.2 (2.6 to 6.9) |
| Alcohol 80-119 g/day | 7.2 (4.2 to 12.8) |
| Alcohol 120+ g/day | 36.7 (17.7 to 80.4) |
| Tobacco 10-19 g/day vs 0-9 | 1.5 (1.0 to 2.4) |
| Tobacco 20-29 g/day | 1.7 (1.0 to 2.8) |
| Tobacco 30+ g/day | 5.2 (2.6 to 10.2) |

- Strong dose-response for both: each higher alcohol category multiplied the odds by about
  2.9, and each tobacco category by about 1.6 (both trend p < 0.001).
- Adjusting for age moved the top alcohol OR from 27.2 to 39.6, showing age confounding.
- No strong evidence of multiplicative interaction between alcohol and tobacco (LRT p = 0.30).
- The main-effects model fit the data adequately (deviance 82.3 on 76 df, p = 0.29).

## How to run

Requires R (4.x) with `dplyr`, `tidyr`, `ggplot2`, `broom`, `scales` and `rmarkdown`.

```r
install.packages(c("dplyr", "tidyr", "ggplot2", "broom", "scales", "rmarkdown"))
rmarkdown::render("analysis.Rmd")
```

## Skills shown

Case-control design, odds ratios, confounding and adjustment, dose-response, effect
modification, Mantel-Haenszel methods and GLMs in R.
