Modelling US County Cancer Mortality: Gaussian Linear Model vs Gamma GLM
================
Virgile Paillet, Lucas Tonet, Théophile Le Gall, Simon Sananes
M1 project — Generalized Linear Models — January 2023

- [1. Data](#1-data)
- [2. Gaussian linear model](#2-gaussian-linear-model)
  - [2.1 Full model and diagnostics](#21-full-model-and-diagnostics)
  - [2.2 Variable selection](#22-variable-selection)
- [3. Gamma GLM](#3-gamma-glm)
  - [3.1 Full model](#31-full-model)
  - [3.2 Variable selection](#32-variable-selection)
  - [3.3 Influential observations](#33-influential-observations)
- [4. Out-of-sample comparison](#4-out-of-sample-comparison)
- [5. Conclusions](#5-conclusions)

**Goal.** We predict the age-adjusted cancer death rate
(`TARGET_deathRate`, deaths per 100,000) in US counties from 30
socio-economic and demographic covariates. We compare two models:

1.  a standard **Gaussian linear model**,
2.  a **Gamma GLM**, motivated by the positive and right-skewed
    response.

For each model family, we diagnose the assumptions, select variables
(stepwise AIC, type I and type II ANOVA, nested-model tests), study
influential points, and compare out-of-sample prediction error.

# 1. Data

The dataset covers 3047 US counties (“OLS Regression Challenge”,
aggregated from the American Community Survey, clinicaltrials.gov and
cancer.gov). We use a random 80/20 train/test split with a fixed seed.

``` r
raw <- read.csv("data/cancer_reg.csv")
rownames(raw) <- raw$Geography     # county name, kept as an identifier only

# Three columns have many missing values and are dropped
na_share <- colMeans(is.na(raw))
round(na_share[na_share > 0], 2)
```

    ##         PctSomeCol18_24      PctEmployed16_Over PctPrivateCoverageAlone 
    ##                    0.75                    0.05                    0.20

``` r
cancer <- raw[, !(names(raw) %in% c("Geography", names(na_share)[na_share > 0]))]

# binnedInc is a decile of median income, given as an interval string -> ordinal rank 1..10
lower <- as.numeric(sub("[\\[(]([0-9.]+),.*", "\\1", cancer$binnedInc))
cancer$binnedInc <- as.numeric(factor(lower, levels = sort(unique(lower))))

set.seed(2023)
train_idx <- sample(nrow(cancer), floor(0.8 * nrow(cancer)))
train <- cancer[train_idx, ]
test  <- cancer[-train_idx, ]
c(train = nrow(train), test = nrow(test), covariates = ncol(train) - 1)
```

    ##      train       test covariates 
    ##       2437        610         29

The response is strictly positive and right-skewed. A Gaussian model is
a reasonable first approximation, but a Gamma model is the more natural
candidate:

``` r
hist(train$TARGET_deathRate, breaks = 60, col = "grey80", border = "white",
     main = "Cancer death rate (train set)", xlab = "deaths per 100,000")
```

![](analysis_files/figure-gfm/hist-1.png)<!-- -->

# 2. Gaussian linear model

## 2.1 Full model and diagnostics

Many covariates are strongly correlated. Examples:

- `avgDeathsPerYear` and `popEst2015` (correlation ≈ 1);
- `medIncome`, `binnedInc`, `povertyPercent` and the insurance-coverage
  variables;
- `MedianAgeMale` and `MedianAgeFemale`;
- `PctWhite`, `PctBlack` and `PctMarriedHouseholds`.

This multicollinearity is a first motivation for variable selection.

``` r
corrplot(cor(train), method = "ellipse", type = "upper", tl.cex = 0.6, tl.col = "black")
```

![](analysis_files/figure-gfm/corrplot-1.png)<!-- -->

``` r
lm_full <- lm(TARGET_deathRate ~ ., data = train)
par(mfrow = c(2, 2)); plot(lm_full); par(mfrow = c(1, 1))
```

![](analysis_files/figure-gfm/lm-full-1.png)<!-- -->

``` r
s <- summary(lm_full)
c(R2 = s$r.squared, adj_R2 = s$adj.r.squared)
```

    ##        R2    adj_R2 
    ## 0.5091527 0.5032389

The residual plots show no obvious trend and a roughly constant spread,
and the Q–Q plot is close to the diagonal. Overall the Gaussian
assumptions look plausible at first sight. The fit, however, is only
moderate: $R^2 \approx$ 0.51. The global F-test strongly rejects the
intercept-only model.

**Influential observations.**

``` r
influenceIndexPlot(lm_full, vars = c("Studentized", "hat", "Cook", "Bonf"), id = list(n = 3))
```

![](analysis_files/figure-gfm/lm-influence-1.png)<!-- -->

``` r
outlierTest(lm_full)
```

    ##                              rstudent unadjusted p-value Bonferroni p
    ## Madison County, Mississippi  7.098059         1.6580e-12   4.0407e-09
    ## Woodson County, Kansas       5.880038         4.6716e-09   1.1385e-05
    ## Williamsburg city, Virginia -5.372017         8.5341e-08   2.0798e-04
    ## Baker County, Georgia       -4.510459         6.7794e-06   1.6521e-02
    ## Echols County, Georgia      -4.454942         8.7755e-06   2.1386e-02

``` r
max(cooks.distance(lm_full))
```

    ## [1] 0.1066284

A few counties are outliers in the Bonferroni sense. None has a Cook’s
distance close to 1, so we keep all observations at this stage.

## 2.2 Variable selection

**Stepwise AIC** in three directions (backward, forward and both):

``` r
lm_null  <- lm(TARGET_deathRate ~ 1, data = train)
scope    <- formula(lm_full)
lm_back  <- step(lm_full, direction = "backward", trace = 0)
lm_forw  <- step(lm_null, scope = scope, direction = "forward", trace = 0)
lm_both  <- step(lm_null, scope = scope, direction = "both", trace = 0)

sapply(list(full = lm_full, backward = lm_back, forward = lm_forw, both = lm_both),
       function(m) c(n_vars = length(coef(m)) - 1, AIC = extractAIC(m)[2]))
```

    ##            full backward  forward     both
    ## n_vars    29.00    20.00    20.00    19.00
    ## AIC    14492.98 14481.43 14485.33 14483.34

**ANOVA-based selection.** We keep the covariates that are significant
at 5% in a type I (sequential) ANOVA, and separately in a type II ANOVA:

``` r
keep_signif <- function(tab) {
  p <- tab[, grep("^Pr", colnames(tab))]
  setdiff(rownames(tab)[!is.na(p) & p < 0.05], "Residuals")
}
lm_anova1 <- lm(reformulate(keep_signif(anova(lm_full)),  "TARGET_deathRate"), data = train)
lm_anova2 <- lm(reformulate(keep_signif(Anova(lm_full)),  "TARGET_deathRate"), data = train)

sapply(list(backward = lm_back, typeI = lm_anova1, typeII = lm_anova2),
       function(m) c(n_vars = length(coef(m)) - 1, AIC = extractAIC(m)[2]))
```

    ##        backward    typeI   typeII
    ## n_vars    20.00    18.00    15.00
    ## AIC    14481.43 14511.16 14522.31

``` r
formula(lm_back)
```

    ## TARGET_deathRate ~ avgAnnCount + avgDeathsPerYear + incidenceRate + 
    ##     medIncome + popEst2015 + povertyPercent + binnedInc + MedianAgeMale + 
    ##     PercentMarried + PctHS18_24 + PctBachDeg18_24 + PctHS25_Over + 
    ##     PctBachDeg25_Over + PctUnemployed16_Over + PctPrivateCoverage + 
    ##     PctEmpPrivCoverage + PctPublicCoverageAlone + PctOtherRace + 
    ##     PctMarriedHouseholds + BirthRate

``` r
summary(lm_back)$adj.r.squared
```

    ## [1] 0.5037769

**Domain check.** Backward selection may have removed variables that we
consider meaningful a priori. `studyPerCap` (cancer clinical trials per
capita) is barely correlated with the other covariates, so if it was
removed we add it back. We then test the resulting model `lm_final`
against the full model with a nested F-test.

``` r
lm_final <- if ("studyPerCap" %in% attr(terms(lm_back), "term.labels")) lm_back else
  update(lm_back, . ~ . + studyPerCap)
anova(lm_final, lm_full)
```

    ## Analysis of Variance Table
    ## 
    ## Model 1: TARGET_deathRate ~ avgAnnCount + avgDeathsPerYear + incidenceRate + 
    ##     medIncome + popEst2015 + povertyPercent + binnedInc + MedianAgeMale + 
    ##     PercentMarried + PctHS18_24 + PctBachDeg18_24 + PctHS25_Over + 
    ##     PctBachDeg25_Over + PctUnemployed16_Over + PctPrivateCoverage + 
    ##     PctEmpPrivCoverage + PctPublicCoverageAlone + PctOtherRace + 
    ##     PctMarriedHouseholds + BirthRate + studyPerCap
    ## Model 2: TARGET_deathRate ~ avgAnnCount + avgDeathsPerYear + incidenceRate + 
    ##     medIncome + popEst2015 + povertyPercent + studyPerCap + binnedInc + 
    ##     MedianAge + MedianAgeMale + MedianAgeFemale + AvgHouseholdSize + 
    ##     PercentMarried + PctNoHS18_24 + PctHS18_24 + PctBachDeg18_24 + 
    ##     PctHS25_Over + PctBachDeg25_Over + PctUnemployed16_Over + 
    ##     PctPrivateCoverage + PctEmpPrivCoverage + PctPublicCoverage + 
    ##     PctPublicCoverageAlone + PctWhite + PctBlack + PctAsian + 
    ##     PctOtherRace + PctMarriedHouseholds + BirthRate
    ##   Res.Df    RSS Df Sum of Sq      F Pr(>F)
    ## 1   2415 912185                           
    ## 2   2407 909782  8    2402.6 0.7946 0.6074

**Assumption tests on the selected model.**

``` r
shapiro.test(residuals(lm_final))
```

    ## 
    ##  Shapiro-Wilk normality test
    ## 
    ## data:  residuals(lm_final)
    ## W = 0.9736, p-value < 2.2e-16

``` r
ncvTest(lm_final)
```

    ## Non-constant Variance Score Test 
    ## Variance formula: ~ fitted.values 
    ## Chisquare = 11.49414, Df = 1, p = 0.00069816

Formal tests reject both normality (Shapiro–Wilk) and homoscedasticity
(Breusch–Pagan), even though the residual plots looked reasonable. The
heavy right tail and the variance that grows with the mean point towards
a **Gamma GLM**.

# 3. Gamma GLM

## 3.1 Full model

We use a Gamma family with its canonical **inverse link**,
$1/\mu = X\beta$.

``` r
glm_full <- glm(TARGET_deathRate ~ ., data = train, family = Gamma(link = "inverse"))
par(mfrow = c(2, 2)); plot(glm_full); par(mfrow = c(1, 1))
```

![](analysis_files/figure-gfm/glm-full-1.png)<!-- -->

## 3.2 Variable selection

``` r
glm_null <- glm(TARGET_deathRate ~ 1, data = train, family = Gamma(link = "inverse"))
glm_back <- step(glm_full, direction = "backward", trace = 0)
glm_forw <- step(glm_null, scope = scope, direction = "forward", trace = 0)
glm_both <- step(glm_null, scope = scope, direction = "both", trace = 0)
glm_anova1 <- glm(reformulate(keep_signif(anova(glm_full, test = "F")), "TARGET_deathRate"),
                  data = train, family = Gamma(link = "inverse"))
glm_anova2 <- glm(reformulate(keep_signif(Anova(glm_full)), "TARGET_deathRate"),
                  data = train, family = Gamma(link = "inverse"))

sapply(list(full = glm_full, backward = glm_back, forward = glm_forw, both = glm_both,
            typeI = glm_anova1, typeII = glm_anova2),
       function(m) c(n_vars = length(coef(m)) - 1, AIC = AIC(m)))
```

    ##            full backward  forward     both    typeI   typeII
    ## n_vars    29.00    21.00    18.00    18.00    22.00    18.00
    ## AIC    21499.15 21487.54 21515.94 21515.94 21493.78 21501.22

The deviance test of the backward model against the full model does not
reject the backward model:

``` r
anova(glm_back, glm_full, test = "F")
```

    ## Analysis of Deviance Table
    ## 
    ## Model 1: TARGET_deathRate ~ avgAnnCount + avgDeathsPerYear + incidenceRate + 
    ##     medIncome + popEst2015 + binnedInc + MedianAgeMale + PercentMarried + 
    ##     PctNoHS18_24 + PctHS18_24 + PctBachDeg18_24 + PctHS25_Over + 
    ##     PctBachDeg25_Over + PctUnemployed16_Over + PctPrivateCoverage + 
    ##     PctEmpPrivCoverage + PctPublicCoverage + PctWhite + PctOtherRace + 
    ##     PctMarriedHouseholds + BirthRate
    ## Model 2: TARGET_deathRate ~ avgAnnCount + avgDeathsPerYear + incidenceRate + 
    ##     medIncome + popEst2015 + povertyPercent + studyPerCap + binnedInc + 
    ##     MedianAge + MedianAgeMale + MedianAgeFemale + AvgHouseholdSize + 
    ##     PercentMarried + PctNoHS18_24 + PctHS18_24 + PctBachDeg18_24 + 
    ##     PctHS25_Over + PctBachDeg25_Over + PctUnemployed16_Over + 
    ##     PctPrivateCoverage + PctEmpPrivCoverage + PctPublicCoverage + 
    ##     PctPublicCoverageAlone + PctWhite + PctBlack + PctAsian + 
    ##     PctOtherRace + PctMarriedHouseholds + BirthRate
    ##   Resid. Df Resid. Dev Df Deviance      F Pr(>F)
    ## 1      2415     30.271                          
    ## 2      2407     30.217  8 0.054441 0.5498 0.8194

**Pruning non-significant terms.** Some coefficients of the backward
model may not be significant at 5%. Following the original analysis, we
remove the least significant one, test the reduced model against the
backward model, and repeat until every remaining term is significant.

``` r
glm_final <- glm_back
repeat {
  p <- summary(glm_final)$coefficients[-1, 4]
  if (all(p < 0.05)) break
  drop_var  <- names(which.max(p))
  candidate <- update(glm_final, as.formula(paste(". ~ . -", drop_var)))
  if (anova(candidate, glm_final, test = "F")$`Pr(>F)`[2] < 0.05) break
  cat("dropped:", drop_var, "\n")
  glm_final <- candidate
}
```

    ## dropped: PctUnemployed16_Over

``` r
formula(glm_final)
```

    ## TARGET_deathRate ~ avgAnnCount + avgDeathsPerYear + incidenceRate + 
    ##     medIncome + popEst2015 + binnedInc + MedianAgeMale + PercentMarried + 
    ##     PctNoHS18_24 + PctHS18_24 + PctBachDeg18_24 + PctHS25_Over + 
    ##     PctBachDeg25_Over + PctPrivateCoverage + PctEmpPrivCoverage + 
    ##     PctPublicCoverage + PctWhite + PctOtherRace + PctMarriedHouseholds + 
    ##     BirthRate

## 3.3 Influential observations

``` r
influenceIndexPlot(glm_final, vars = c("Studentized", "hat", "Cook"), id = list(n = 3))
```

![](analysis_files/figure-gfm/glm-influence-1.png)<!-- -->

``` r
cd <- cooks.distance(glm_final)
head(sort(cd, decreasing = TRUE), 3)
```

    ##          Union County, Florida Los Angeles County, California 
    ##                     1.33905485                     0.08305735 
    ##    Williamsburg city, Virginia 
    ##                     0.06793154

As a robustness check, we refit the final model without the most
influential county (the one with the largest Cook’s distance). Its test
error is reported in the next section.

``` r
most_influential <- names(which.max(cd))
most_influential
```

    ## [1] "Union County, Florida"

``` r
glm_robust <- update(glm_final, data = train[rownames(train) != most_influential, ])
```

# 4. Out-of-sample comparison

We compare the models by root-mean-squared error (RMSE) on the training
set and on the held-out test set. Predictions are on the response scale.

``` r
models <- list(
  "LM full"                 = lm_full,
  "LM backward"             = lm_back,
  "LM final"                = lm_final,
  "GLM Gamma full"          = glm_full,
  "GLM Gamma backward"      = glm_back,
  "GLM Gamma final"         = glm_final,
  "GLM Gamma final (robust)" = glm_robust
)
results <- t(sapply(models, function(m) c(
  n_vars     = length(coef(m)) - 1,
  RMSE_train = rmse(predict(m, train, type = "response"), train$TARGET_deathRate),
  RMSE_test  = rmse(predict(m, test,  type = "response"), test$TARGET_deathRate)
)))
kable(results, digits = 2)
```

|                          | n_vars | RMSE_train | RMSE_test |
|:-------------------------|-------:|-----------:|----------:|
| LM full                  |     29 |      19.32 |     18.66 |
| LM backward              |     20 |      19.35 |     18.68 |
| LM final                 |     21 |      19.35 |     18.68 |
| GLM Gamma full           |     29 |      19.78 |     18.85 |
| GLM Gamma backward       |     21 |      19.82 |     18.75 |
| GLM Gamma final          |     20 |      19.85 |     18.78 |
| GLM Gamma final (robust) |     20 |      23.23 |     18.77 |

``` r
pred_lm  <- predict(lm_final,  test)
pred_glm <- predict(glm_final, test, type = "response")
par(mfrow = c(1, 2))
for (p in list(list(pred_lm, "LM final"), list(pred_glm, "Gamma GLM final"))) {
  plot(p[[1]], test$TARGET_deathRate, pch = 16, cex = 0.5, col = rgb(0, 0, 0, 0.4),
       xlab = "predicted", ylab = "observed", main = p[[2]])
  abline(0, 1, col = "red", lwd = 2)
}
```

![](analysis_files/figure-gfm/compare-plot-1.png)<!-- -->

``` r
par(mfrow = c(1, 1))
```

# 5. Conclusions

- **Selection works.** The selected models have about a third fewer
  covariates than the full model, with essentially the same test error.
  The selection removes redundant, collinear covariates without losing
  predictive power.
- **The Gaussian model wins on prediction.** The Gamma GLM was motivated
  by the rejected normality and homoscedasticity tests, but it does not
  improve point predictions: its test RMSE is slightly *higher* (18.78
  against 18.68). A better-specified error distribution mainly pays off
  in inference (standard errors, prediction intervals), not in the
  conditional mean.
- **A single county dominates the Gamma fit.** Union County, Florida has
  a Cook’s distance of 1.34. Removing it barely changes the test error.
  The refitted model’s training RMSE goes up only because it is still
  scored on that county, which it no longer tries to fit.
- **Explained variance is limited.** About half the variance remains
  unexplained, which suggests omitted variables (for example smoking or
  obesity rates, or regional effects) rather than a poor choice of model
  family.
- **Limits.** Several covariates are near-duplicates (for example the
  coverage variables), so individual coefficients should not be
  interpreted causally. Stepwise selection on the same data also makes
  the reported p-values optimistic.
