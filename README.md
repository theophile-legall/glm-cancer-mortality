# US County Cancer Mortality: Linear Model vs Gamma GLM

> **M1 Applied Mathematics — Generalized Linear Models**
> **January 2023** · Team project with Virgile Paillet, Lucas Tonet and Simon Sananes

We predict the age-adjusted cancer death rate of about 3,000 US counties from 29 socio-economic covariates. The project compares a **Gaussian linear model** with a **Gamma GLM (inverse link)** end to end:

- diagnostics of the model assumptions,
- multicollinearity,
- variable selection (stepwise AIC, type I and type II ANOVA, nested F and deviance tests),
- influential-point analysis (studentized residuals, leverage, Cook's distance, Bonferroni outlier test),
- out-of-sample evaluation.

👉 **Full analysis, with code, output and figures: [`analysis.md`](analysis.md)** (source: [`analysis.Rmd`](analysis.Rmd))

## Results

Root-mean-squared error in deaths per 100,000, with an 80/20 train/test split:

| Model | # covariates | RMSE train | RMSE test |
|---|---:|---:|---:|
| Linear, full | 29 | 19.32 | **18.66** |
| Linear, backward AIC + domain check | 21 | 19.35 | 18.68 |
| Gamma GLM, full | 29 | 19.78 | 18.85 |
| Gamma GLM, backward AIC + pruning | 20 | 19.85 | 18.78 |
| Gamma GLM, final, without the most influential county | 20 | 23.23 | 18.77 |

<p align="center">
  <img src="analysis_files/figure-gfm/compare-plot-1.png" width="720" alt="Predicted vs observed death rate on the test set">
</p>

**Takeaways**

- **Variable selection** removes about a third of the covariates at no cost in test error. Many covariates are near-duplicates, for example population and number of deaths (correlation ≈ 1), or income and insurance coverage.
- **Shapiro–Wilk and Breusch–Pagan reject normality and homoscedasticity** for the linear model. This motivates the Gamma GLM. Yet the Gamma GLM does **not** predict better: a better-specified error distribution helps inference, not the conditional mean.
- **One county (Union County, FL) has a Cook's distance above 1** in the Gamma fit. Removing it leaves the test error unchanged.
- Both models explain only about half of the variance (R² ≈ 0.51). The limit comes from missing covariates, not from the choice of model family.

## Repository

```
├── analysis.Rmd                  # analysis source (R Markdown)
├── analysis.md                   # rendered analysis, readable on GitHub
├── analysis_files/figure-gfm/    # figures
├── data/cancer_reg.csv           # dataset (3,047 counties × 34 columns)
└── report/
    ├── original_report_fr.pdf    # original 4-page report (French, Jan 2023)
    └── original_notebook_fr.pdf  # original rendered R Markdown (French, Jan 2023)
```

To reproduce in R (≥ 4.1):

```r
install.packages(c("rmarkdown", "knitr", "car", "corrplot"))
rmarkdown::render("analysis.Rmd")
```

## Data

The data is the public *OLS Regression Challenge* dataset (data.world / Kaggle). It aggregates US county statistics from the American Community Survey (census.gov), clinicaltrials.gov and cancer.gov. The file used here is a [public mirror](https://github.com/Arnab777as3uj/STAT6021-Cancer-Prediction-Project) of `cancer_reg.csv`.

## Note on this version

The project was submitted in January 2023, in French. For publication (December 2026) it was translated into English and cleaned up. The analysis pipeline and the modelling choices are unchanged. The changes are:

- **Fixed RMSE bug.** For every model except the full one, the original code computed `sqrt(sum(pred - y)^2)` instead of `sqrt(sum((pred - y)^2))`, i.e. |sum of errors|/√n rather than an RMSE. On the training set, least-squares residuals sum to about zero, so this made the selected models look far better than the full model. With the correct metric, all models perform about the same.
- **Re-created train/test split.** The original course split was not kept, so the public dataset is re-split 80/20 with a fixed seed. The numbers are therefore close to, but not identical with, those of the original report.
- **Data-driven model choices.** Formulas and variable lists that were hard-coded after reading the output are now computed from the data (selected variables, significant terms, most influential county), so the analysis stays consistent with the data.
- **Code cleanup.** Unused packages were removed and the income deciles are now encoded programmatically.
