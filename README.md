# Biostatistics Projects

Biostatistical analyses in R, written as reproducible R Markdown reports. Each folder has
its own README with the question, data source, methods, results and how to run it, and a
rendered report (`analysis.md`) showing the code and its output.

| Project | Language | What it covers |
|---|---|---|
| [Survival in advanced lung cancer](survival-analysis-lung-cancer/) | R | Kaplan-Meier curves, log-rank test, Cox proportional hazards regression and Schoenfeld residual checks |
| [Alcohol, tobacco and esophageal cancer](case-control-esophageal-cancer/) | R | Case-control analysis: logistic regression, odds ratios, confounding, dose-response, interaction and Mantel-Haenszel |

## Figures

| Lung cancer survival | Esophageal cancer case-control |
|---|---|
| ![Kaplan-Meier curves by sex](survival-analysis-lung-cancer/figures/km-plot-1.png) | ![Adjusted odds ratios](case-control-esophageal-cancer/figures/or-plot-1.png) |
| ![Adjusted hazard ratios](survival-analysis-lung-cancer/figures/forest-plot-1.png) | ![Crude odds ratios](case-control-esophageal-cancer/figures/crude-plot-1.png) |

## Running the projects

Install R 4.x, then:

```r
install.packages(c("survival", "dplyr", "tidyr", "ggplot2", "broom", "scales", "rmarkdown"))
rmarkdown::render("survival-analysis-lung-cancer/analysis.Rmd")
rmarkdown::render("case-control-esophageal-cancer/analysis.Rmd")
```

Related: [Epidemiology](https://github.com/rachnadherwani/Epidemiology) (outbreak
investigation, SIR modeling and NetLogo agent-based models).
