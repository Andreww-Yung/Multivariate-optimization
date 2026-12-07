# Nonlinear Logistic Least Squares Optimizer in R

A self-contained R implementation of **Newton-Raphson** (with optional Hessian modification and step-halving line search) and **BFGS** quasi-Newton methods (with and without step-halving) for fitting a three-parameter logistic regression model, paired with a parametric bootstrap for parameter uncertainty.

## Overview

Given predictors $x_1, \dots, x_n$ and responses $y_1, \dots, y_n$, the model fits:

$$f(x; \beta) = \frac{\beta_1}{1 + \exp(\beta_2 + \beta_3 x)}, \quad \beta = (\beta_1, \beta_2, \beta_3)^\top$$

by minimizing the residual sum of squares:

$$\mathrm{RSS}(\beta) = \sum_{i=1}^{n} \left(y_i - f(x_i; \beta)\right)^2$$

### Key Features
* **Analytical Derivatives:** Vectorized gradient (`grad_r`) and exact Hessian (`hess_r`) assembled using the Gauss-Newton / second-order residual structure $2(G^\top G - S)$.
* **Stabilized Newton-Raphson (`newton_raphson`):** Supports Cholesky-checked diagonal damping (`modify = TRUE`) to enforce positive definiteness and backtracking step-halving (`halve = TRUE`) to enforce monotonic RSS descent.
* **Quasi-Newton Solvers (`bfgs` & `bfgs_half`):** Inverse-Hessian approximation with positive curvature safeguards ($s^\top y > 10^{-10}$), descent-direction resets, and optional step-halving.
* **Unified Results Table:** Collects convergence status, iteration counts, RSS, and parameter estimates across methods and starting values into a single `data.frame`.
* **Parametric Bootstrap:** Resamples synthetic responses $y^* = \hat{y} + \varepsilon$, $\varepsilon \sim \mathcal{N}(0, \hat{\sigma}^2)$ to estimate parameter distributions and 95% quantile intervals.

## Repository Structure

```text
.
├── nonlinreg.csv                    # Input dataset (predictor in col 1, response in col 2)
├── Multivariate_Optimization.R      # Model, derivatives, optimizers, benchmark table, and bootstrap
└── README.md                        # Project documentation
```

## Requirements & Usage

* **Language:** R (base R only; no external packages required for the core routines).

Place `nonlinreg.csv` in your working directory and run the script:

```r
source("optimizer_study.R")
print(results_df)
```

## Experiments & Comparison Matrix

The script evaluates four solver configurations across two starting-point regimes (`default` linearized logit start vs. a poor starting point `b_bad = c(50, 3, -0.5)`):

| Method | `halve` / `modify` | Default Start (`b0 = NULL`) | Poor Start (`b_bad`) | Purpose |
| :--- | :--- | :--- | :--- | :--- |
| `newton_raphson` | `FALSE`, `FALSE` | Baseline damped-free Newton | Tests sensitivity to non-convexity / poor `H` |
| `newton_raphson_hs` | `TRUE`, `TRUE` | Stabilized Newton | Tests Cholesky damping + step-halving recovery |
| `bfgs` | Unhalved (`s = p`) | Quasi-Newton baseline | Tests unguarded quasi-Newton steps |
| `bfgs_half` | Step-halving (`t = 1/2^k`) | Line-search quasi-Newton | Tests line-search stabilization on BFGS |

All runs are summarized in `results_df` with columns: `method`, `start_type`, `converged`, `iterations`, `rss`, `beta_1`, `beta_2`, and `beta_3`.

## Parametric Bootstrap

Using the converged estimate $\hat{\beta}$ from `newton_raphson(..., halve = TRUE, modify = TRUE)` and residual scale $\hat{\sigma} = \sqrt{\mathrm{RSS} / (n - 3)}$, the script runs $B = 2000$ parametric bootstrap replicates (`set.seed(1)`) refitting the model on simulated series and computing:
* The bootstrap mean of $\hat{\beta}_3$ (`beta2_star` in the script).
* The 2.5% and 97.5% quantiles for a 95% confidence interval.
* A histogram of the bootstrap distribution.

## Notes & Limitations
* Default initialization (`1.1 * max(y)` followed by `log(B0 / y - 1)`) assumes positive responses strictly below `B0` so `log()` remains finite.
* `newton_raphson` stops at `1e-10` during step-halving and `bfgs_half` stops at `1e-12` to prevent infinite subdivision on flat or ill-conditioned regions.
