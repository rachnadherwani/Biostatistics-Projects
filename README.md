# Biostatistics Projects

Biostatistical analyses in R, written as reproducible R Markdown reports. Each folder has
its own README with the question, data source, methods, results and how to run it, and a
rendered report (`analysis.md`) showing the code and its output.

| Project | Language | What it covers |
|---|---|---|
| [Survival in advanced lung cancer](survival-analysis-lung-cancer/) | R | Kaplan-Meier curves, log-rank test, Cox proportional hazards regression and Schoenfeld residual checks |
| [Alcohol, tobacco and esophageal cancer](case-control-esophageal-cancer/) | R | Case-control analysis: logistic regression, odds ratios, confounding, dose-response, interaction and Mantel-Haenszel |

![Kaplan-Meier curves by sex](survival-analysis-lung-cancer/figures/km-plot-1.png)

## Running the projects

Install R 4.x, then:

```r
install.packages(c("survival", "dplyr", "tidyr", "ggplot2", "broom", "scales", "rmarkdown"))
rmarkdown::render("survival-analysis-lung-cancer/analysis.Rmd")
rmarkdown::render("case-control-esophageal-cancer/analysis.Rmd")
```

Related: [Epidemiology](https://github.com/Lazykhaleesi/Epidemiology) (outbreak
investigation, SIR modeling and NetLogo agent-based models).
