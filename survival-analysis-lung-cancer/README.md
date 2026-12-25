# Survival in Advanced Lung Cancer (R)

Kaplan-Meier estimation, log-rank testing and Cox proportional hazards regression
on a classic oncology cohort, written as a reproducible R Markdown report.

**Full report with code and output:** [analysis.md](analysis.md)

![Kaplan-Meier curves by sex](figures/km-plot-1.png)

## Question

Among patients with advanced lung cancer, does survival differ by sex, and does that
difference hold after adjusting for age, ECOG performance status and weight loss?

## Data

`lung` from the R **survival** package: 228 patients from the North Central Cancer
Treatment Group (NCCTG), with survival time in days and a death/censoring indicator.

> Loprinzi CL, Laurie JA, Wieand HS, et al. Prospective evaluation of prognostic
> variables from patient-completed questionnaires. *J Clin Oncol.* 1994;12(3):601-607.

## Methods

- Kaplan-Meier survival curves with 95% confidence intervals, and 6- and 12-month survival
- Log-rank test comparing men and women
- Crude and adjusted Cox proportional hazards models (complete cases, n = 213)
- Proportional hazards check with scaled Schoenfeld residuals (`cox.zph`)

## Key results

| Measure | Men | Women |
|---|---|---|
| Median survival | 8.9 months | 14.0 months |
| 12-month survival | 34% (95% CI 26 to 43%) | 53% (95% CI 42 to 66%) |

- Log-rank test: chi-square 10.3 on 1 df, p = 0.001.
- Adjusted hazard ratio for women vs men: **0.55 (95% CI 0.39 to 0.78)**.
- Poor performance status (ECOG 2-3 vs 0) carried the largest risk: HR 2.77 (1.69 to 4.53).

![Adjusted hazard ratios](figures/forest-plot-1.png)

- No clear global violation of proportional hazards (p = 0.36); the sex term was
  borderline (p = 0.09), noted as a limitation.

![Schoenfeld residual checks](figures/ph-plot-1.png)

## How to run

Requires R (4.x) with `survival`, `dplyr`, `ggplot2`, `broom`, `scales` and `rmarkdown`.

```r
install.packages(c("survival", "dplyr", "ggplot2", "broom", "scales", "rmarkdown"))
rmarkdown::render("analysis.Rmd")
```

This rebuilds `analysis.md` and the plots in `figures/`.

## Skills shown

Time-to-event analysis, censoring, hazard ratios, model diagnostics, `tidyverse`
data handling, `ggplot2` graphics and literate programming with R Markdown.
