
# MNR: Multivariate Normal Regression

[![R-CMD-check](https://github.com/zrmacc/MNR/workflows/R-CMD-check/badge.svg)](https://github.com/zrmacc/MNR/actions)

Zachary R. McCaw <br> Updated: 2026-03-06

# Package Vignette

# Contents

- [Introduction](#introduction)
- [Methods](#methods)
- [Example Data](#example-data)
- [Estimation](#estimation)
- [Inference](#inference)

# Introduction

## Overview

Suppose that a multivariate normal outcome vector is observed for each
subject. This package considers the general case where separate
regression models are specified for each element of the outcome vector,
and the outcome covariance matrix is left unstructured. Utilities are
provided for model estimation and for inference on the regression
parameters.

## Model

Suppose an outcome vector $y_{i}\in\mathbb{R}^{k}$ is observed for each
subject. Let $y_{ij}$ denote the $j$th element of $y_{i}$. A regression
model for the subject-specific mean of the $j$th element is given by:

$$
\mu_{ij} = x_{ij}'\beta_{j}
$$

Conditional on covariates, the outcome follows a multivariate normal
distribution with unstructured covariance:

$$
y_{i}\big|(x_{i1},\cdots,x_{ik}) \sim N \left(
\begin{array}{c}
x_{i1}'\beta_{1} \\
\vdots \\
x_{ik}'\beta_{k}
\end{array}
\right), \Sigma
$$

where $\Sigma$ is a $k \times k$ positive definite matrix. The full
parameter is $\theta = (\beta_1,\ldots,\beta_k,\Sigma)$.

# Methods

## Model estimation

The log-likelihood for the multivariate normal regression model (up to
an additive constant) is

$$
\ell(\theta) = -\frac{n}{2} \log \det \Sigma - \frac{1}{2} \sum_{i=1}^{n} (y_i - \mu_i)' \Sigma^{-1} (y_i - \mu_i),
$$

where $\mu_i = (\mu_{i1},\ldots,\mu_{ik})'$ with
$\mu_{ij} = x_{ij}'\beta_j$, and $n$ is the number of subjects.
Equivalently, with residual matrix $E$ (rows as subjects, columns as
outcomes),

$$
\ell(\theta) = -\frac{n}{2} \log \det \Sigma - \frac{n}{2} \operatorname{tr}\bigl( \Sigma^{-1} \widehat{\Sigma}_E \bigr), \quad \widehat{\Sigma}_E = \frac{1}{n} E'E.
$$

For fixed $\Sigma$, the maximum over $\beta$ is achieved by generalized
least squares: each $\beta_j$ is updated by regressing the $j$th outcome
on $X_j$, with a linear combination of the other outcomes’ residuals as
offset, using the precision matrix $\Sigma^{-1}$. For fixed $\beta$ (and
hence fixed $E$), the likelihood is maximized at
$\widehat{\Sigma} = \widehat{\Sigma}_E$. The package alternates between
updating $\beta$ and $\Sigma$ until the increase in $\ell(\theta)$ falls
below a tolerance. This is a block coordinate ascent algorithm that
converges to the maximum likelihood estimate.

## Score test

Consider testing a null hypothesis that restricts a subset of the
regression coefficients for one outcome. Partition the design for that
outcome as $Z = (Z_a, Z_b)$, with $Z_a$ the columns fixed under the
null, and write $\beta = (\beta_a, \beta_b)'$ with
$\beta_a = \beta_{1,j}^{\dagger}$ under $H_0$. The score (gradient) for
$\beta_a$ evaluated at the null fit is

$$
U_{\beta_a} = Z_a' \, \widetilde{\Sigma}^{-1} \, e_{\cdot 1},
$$

where $\widetilde{\Sigma}$ is the residual covariance estimate under the
null, $e$ is the $n \times k$ residual matrix, and $e_{\cdot 1}$ is its
first column (target outcome). The efficient information for $\beta_a$
given nuisance parameters is the Schur complement

$$
J_{\beta_a \beta_a \mid \eta} = J_{\beta_a \beta_a} - J_{\beta_a \eta} \, J_{\eta \eta}^{-1} \, J_{\eta \beta_a},
$$

where $J_{\beta_a \beta_a} = \widetilde{\Sigma}^{11} \, Z_a' Z_a$, and
the cross-blocks $J_{\beta_a \eta}$ involve $Z_a$, the design matrices
for all outcomes, and entries of $\widetilde{\Sigma}^{-1}$. Here $J$
denotes the information matrix. The score statistic is

$$
T_S = U_{\beta_a}' \, J_{\beta_a \beta_a \mid \eta}^{-1} \, U_{\beta_a}.
$$

Under $H_0$, $T_S$ is asymptotically $\chi^2_d$, where $d$ is the number
of constraints (number of columns of $Z_a$). The package computes $T_S$,
$d$, and the corresponding $p$-value.

# Example Data

Below, data are simulated for $n = 10^3$ subjects. The outcome is
trivariate normal $y_{i} \in \mathbb{R}^{3}$. The covariance structure
is exchangeable with diagonal 1 and off-diagonal $\rho = 0.5$. Separate
regression models are specified for each component of $y_{i}$: the mean
of the first, second, and third components depends on a design matrix
with an intercept and two, three, or four standard normal covariates,
respectively.

``` r
library(MNR)
set.seed(100)

n_obs <- 1e3
design_1 <- cbind(1, matrix(rnorm(2 * n_obs), nrow = n_obs))
colnames(design_1) <- c("int", paste0("x0", seq_len(2)))
design_2 <- cbind(1, matrix(rnorm(3 * n_obs), nrow = n_obs))
colnames(design_2) <- c("int", paste0("x1", seq_len(3)))
design_3 <- cbind(1, matrix(rnorm(4 * n_obs), nrow = n_obs))
colnames(design_3) <- c("int", paste0("x2", seq_len(4)))
design_list <- list(design_1, design_2, design_3)

beta_1 <- c(-1, 0.1, -0.1)
beta_2 <- c(1, -0.1, 0.1, 0)
beta_3 <- c(0, 0.1, -0.1, 0.1, -0.1)
beta_list <- list(beta_1, beta_2, beta_3)

sigma <- array(0.5, dim = c(3, 3)) + 0.5 * diag(3)
outcome_mat <- RMNR(x = design_list, b = beta_list, s = sigma)
```

## Data formatting

The outcome is supplied as a numeric matrix with observations in rows.
Covariates are supplied as a *list* of numeric matrices, one per column
of the outcome matrix.

# Estimation

Parameters are estimated for the trivariate normal data above. The
fitted object is of class `mnr`. The `show` method prints a table of
estimated regression coefficients with standard errors, Wald confidence
intervals, and $p$-values. The fitted model contains:

- Regression coefficients: `coef(fit)` or `fit@coefficients`
- Outcome covariance matrix: `vcov(fit, type = "Outcome")` or
  `fit@covariance`
- Information matrix for regression parameters:
  `vcov(fit, type = "Information")` or `fit@information`
- Residual matrix: `resid(fit)` or `fit@residuals`

``` r
fit <- FitMNR(y = outcome_mat, x = design_list, eps = 1e-8)
cat("Show method for fitted model:\n")
show(fit)
cat("\n")
cat("Comparison of estimated coefficients with the truth:\n")
coeff_est <- coef(fit)
comparison <- data.frame(
  coeff_est[, c("outcome", "coeff")],
  est = round(coeff_est$point, digits = 3),
  truth = unlist(beta_list)
)
print(comparison)
```

    ## 0 update(s) performed before tolerance limit.
    ## 
    ## Show method for fitted model:
    ##    outcome coeff    point     se       l       u         p
    ## 1       y1   int -1.00000 0.0313 -1.0600 -0.9420 5.08e-225
    ## 2       y1   x01  0.14400 0.0248  0.0956  0.1930  6.28e-09
    ## 3       y1   x02 -0.09480 0.0261 -0.1460 -0.0436  2.84e-04
    ## 4       y2   int  0.99900 0.0308  0.9390  1.0600 1.78e-230
    ## 5       y2   x11 -0.02920 0.0244 -0.0770  0.0186  2.31e-01
    ## 6       y2   x12  0.12000 0.0266  0.0680  0.1720  6.28e-06
    ## 7       y2   x13  0.01020 0.0263 -0.0413  0.0616  6.99e-01
    ## 8       y3   int  0.00249 0.0303 -0.0569  0.0619  9.34e-01
    ## 9       y3   x21  0.11400 0.0262  0.0622  0.1650  1.47e-05
    ## 10      y3   x22 -0.11000 0.0258 -0.1600 -0.0590  2.19e-05
    ## 11      y3   x23  0.07010 0.0261  0.0189  0.1210  7.27e-03
    ## 12      y3   x24 -0.07860 0.0258 -0.1290 -0.0281  2.27e-03
    ## 
    ## Comparison of estimated coefficients with the truth:
    ##    outcome coeff    est truth
    ## 1       y1   int -1.003  -1.0
    ## 2       y1   x01  0.144   0.1
    ## 3       y1   x02 -0.095  -0.1
    ## 4       y2   int  0.999   1.0
    ## 5       y2   x11 -0.029  -0.1
    ## 6       y2   x12  0.120   0.1
    ## 7       y2   x13  0.010   0.0
    ## 8       y3   int  0.002   0.0
    ## 9       y3   x21  0.114   0.1
    ## 10      y3   x22 -0.110  -0.1
    ## 11      y3   x23  0.070   0.1
    ## 12      y3   x24 -0.079  -0.1

# Inference

Hypotheses are tested on the fitted model. The outcome of interest is
selected with `j`. The null hypothesis is specified by a logical vector
`fixed_cols`: entries that are fixed under the null are `TRUE`, and
those estimated under the null are `FALSE`. At least one entry must be
`TRUE` (to define a test) and at least one must be `FALSE` (so the null
model is estimable).

- First test: $H_{0}: \beta_{13} = 0$ (false).
- Second test: $H_{0}: \beta_{24} = 0$ (true).
- Third test: $H_{0}: \beta_{32} = \cdots = \beta_{35} = 0$ (false).
- Fourth test: $H_{0}: \beta_{32} = \beta_{34} = 0.1$ (true).

``` r
cat("Test b13 = 0 (false):\n")
ScoreMNR(y = outcome_mat, j = 1, x = design_list, fixed_cols = c(FALSE, FALSE, TRUE))
cat("\n")
cat("Test b24 = 0 (true):\n")
ScoreMNR(y = outcome_mat, j = 2, x = design_list, fixed_cols = c(FALSE, FALSE, FALSE, TRUE))
cat("\n")
cat("Test b32 = ... = b35 = 0 (false):\n")
ScoreMNR(y = outcome_mat, j = 3, x = design_list, fixed_cols = c(FALSE, TRUE, TRUE, TRUE, TRUE))
cat("\n")
cat("Test b32 = b34 = 0.1 (true):\n")
ScoreMNR(y = outcome_mat, j = 3, x = design_list, b_null = c(0.1, 0.1), fixed_cols = c(FALSE, TRUE, FALSE, TRUE, FALSE))
```

    ## Test b13 = 0 (false):
    ##        Score           df            p 
    ## 1.248526e+01 1.000000e+00 4.101755e-04 
    ## 
    ## Test b24 = 0 (true):
    ##     Score        df         p 
    ## 0.1903669 1.0000000 0.6626114 
    ## 
    ## Test b32 = ... = b35 = 0 (false):
    ##        Score           df            p 
    ## 5.099965e+01 4.000000e+00 2.232591e-10 
    ## 
    ## Test b32 = b34 = 0.1 (true):
    ##     Score        df         p 
    ## 1.7604061 2.0000000 0.4146987

## Repeated score test

To test association between one outcome and each column of a matrix
(e.g. genotypes), use `RScoreMNR`. It fits the null model once and
reuses it for each column, so `g` may contain missing values. The
outcome and design matrices should not contain missing values.

``` r
genotype <- replicate(2000, rbinom(n = 1000, size = 2, prob = 0.25))
storage.mode(genotype) <- "numeric"
genotype[sort(sample(length(genotype), size = 0.01 * length(genotype)))] <- NA
pvals <- RScoreMNR(y = outcome_mat, g = genotype, x = design_list, report = TRUE)
mean(pvals <= 0.05)
```
