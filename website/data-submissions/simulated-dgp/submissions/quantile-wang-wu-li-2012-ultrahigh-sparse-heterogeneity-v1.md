# Sparse high-dimensional quantile regression with correlated covariates at a lower quantile level

## Research question

- **Primary domain.** `quantile`
- **Keywords.** High-dimensional quantile regression; Sparse signal; Correlated design; Lower-tail quantile
- **Question and intended use.** Estimate the conditional 0.3-quantile at one fixed covariate profile when twelve correlated covariates are observed but only three carry signal. This is a candidate for evaluation; scientific acceptance is pending.
- **Behavior under test.** Recover a lower-tail conditional quantile under a sparse, correlated design in which the number of candidate covariates is large relative to the sample size and the remaining coefficients are exactly zero. Shrinkage or screening that discards a true signal, or that fails to remove a correlated decoy, moves the estimate away from the target. The level is below the median, where the quantile check loss is asymmetric and penalty tuning is most delicate.

## Study design and data source

- **Motivation and references.** [Wang, L., Wu, Y. and Li, R. (2012). Quantile regression for analyzing heterogeneity in ultra-high dimension. Journal of the American Statistical Association 107(497), 214-222. DOI: 10.1080/01621459.2012.656014.](https://doi.org/10.1080/01621459.2012.656014), simulation designs for penalized quantile regression with a sparse coefficient vector in high dimension, namely $n = 300$, $p = 400$ and 600, AR(1) multivariate-normal covariates with correlation $0.5^{{|j-k|}}$, standard-normal disturbances and $\tau \in \{0.3, 0.5, 0.7\}$. The source supports the sparse linear quantile mechanism, the correlated Gaussian design, the correlation parameter and the level $\tau = 0.3$. One departure is declared: the source's response is heteroscedastic, with the first covariate entering the scale only, while this design is homoscedastic and carries heterogeneity through the choice of $\tau$. The coefficient values, the twelve-covariate truncation of $p = 400$, the query point and the sample sizes are declared settings of this collection and do not reproduce the paper's tables.
- **Population and sampling.** Independent individuals; i.i.d. rows, twelve covariates drawn from a stationary Gaussian AR(1) design with marginal variance one, so covariates are correlated but not collinear. Proposed smoke-check size n = 128 and benchmark size n = 400 are editorial choices. Nothing else is latent or missing.

## DAG and identification

- **Variables and causal structure.** `X1` to `X12` are observed covariates with an AR(1) dependence structure; `Y` is the observed outcome. The coefficients on `X4` to `X12` are exactly zero, so those columns are observed but inactive. No treatment and no latent variable; the target is a functional of the observed-data law.
- **DAG edges.** `X1 -> Y, X2 -> Y, X3 -> Y, X4 -> Y, X5 -> Y, X6 -> Y, X7 -> Y, X8 -> Y, X9 -> Y, X10 -> Y, X11 -> Y, X12 -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) a sparse linear conditional quantile function at the registered level; (iii) a continuous error law and unit conditional scale, so the quantile is unique; (iv) the AR(1) design has a nonsingular covariance, so no regressor is a deterministic function of the others. No causal assumption is invoked.

```mermaid
flowchart LR
  X1["X1 (observed covariate)"]
  X2["X2 (observed covariate)"]
  X3["X3 (observed covariate)"]
  X4["X4 (observed covariate)"]
  X5["X5 (observed covariate)"]
  X6["X6 (observed covariate)"]
  X7["X7 (observed covariate)"]
  X8["X8 (observed covariate)"]
  X9["X9 (observed covariate)"]
  X10["X10 (observed covariate)"]
  X11["X11 (observed covariate)"]
  X12["X12 (observed covariate)"]
  Y["Y (outcome)"]
  X1 --> Y
  X2 --> Y
  X3 --> Y
  X4 --> Y
  X5 --> Y
  X6 --> Y
  X7 --> Y
  X8 --> Y
  X9 --> Y
  X10 --> Y
  X11 --> Y
  X12 --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X1` to `X12` and `Y`. The active set and the coefficients are never exported, and no penalty or screening output is provided to methods.
- **Draw order and scenarios.** Draw `X1` as standard normal, then `Xj = rho * X(j-1) + sqrt(1 - rho^2) * Zj` for j = 2, ..., 12 with independent standard-normal `Zj`, which gives a stationary unit-variance AR(1) design; then the independent standard-normal error; then `Y`. One scenario is registered.

### Structural equations

- **Structural parents.** `X1 -> Y, X2 -> Y, X3 -> Y, X4 -> Y, X5 -> Y, X6 -> Y, X7 -> Y, X8 -> Y, X9 -> Y, X10 -> Y, X11 -> Y, X12 -> Y`

```math
X_1 = Z_1, \qquad X_j = \rho X_{j-1} + \sqrt{1-\rho^{2}}\, Z_j, \quad j = 2, \ldots, 12, \qquad Z_j \overset{\mathrm{iid}}{\sim} \mathrm{Normal}(0,1), \ \rho = 0.5
```

```math
m(X) = \beta_0 + \sum_{j=1}^{12} \beta_j X_j, \qquad \beta = (1.0,\ 2.0,\ 1.5,\ -1.2,\ 0,\ \ldots,\ 0)
```

```math
\epsilon \sim \mathrm{Normal}(0,1), \quad \epsilon \perp X, \qquad Y = m(X) + 1.0 \, \epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X_j, j$ | Observed covariates and index | Stationary Gaussian AR(1), $\rho = 0.5$, unit marginal variance; $j = 1, \ldots, 12$; exported as `X1` to `X12`. |
| $Z_j$ | Standard-normal innovations | Independent standard normal; independent of everything else; never exported. |
| $Y$ | Observed outcome | $m(X) + \epsilon$; exported as `Y`. |
| $m(X)$ | Conditional mean and conditional quantile location | $1.0 + 2.0X_1 + 1.5X_2 - 1.2X_3$; all other slopes are zero. |
| $\rho$ | AR(1) correlation | $0.5$; declared calibration. |
| $\beta$ | Sparse coefficient vector | $(1.0, 2.0, 1.5, -1.2, 0, \ldots, 0)$ on $(1, X_1, \ldots, X_{12})$; active set $\{1,2,3\}$. |
| $\epsilon$ | Disturbance | Independent standard normal per row; never exported. |
| $x_0$ | Query point | $(0.5, 0.3, -0.4, 0, \ldots, 0)$ with nine zeros; interior to the support. |
| $\tau$ | Quantile level | $0.3$. |
| $n, i$ | Table size and row index | $i = 1, \ldots, n$; public check $n = 128$; proposed benchmark $n = 400$. |

## Data-generating process and estimand

- **Estimand.** Conditional quantile. $\theta = Q_{0.3}(Y \mid X = x_0) = m(x_0) + \Phi^{-1}(0.3)$ at the fixed profile $x_0$, on the outcome scale. Because the error is homoskedastic and Gaussian, the same value is $\beta_0 + \beta^\top x_0 + \Phi^{-1}(0.3)$.
- **Truth check.** Analytic: $m(x_0) = 1.0 + 2.0(0.5) + 1.5(0.3) - 1.2(-0.4) = 2.93$, so $\theta = 2.93 + \Phi^{-1}(0.3) = 2.4055994873$. An independent route inverts the conditional CDF built with `math.erf`, and the verifier also checks that perturbing an inactive coordinate of $x_0$ leaves the truth unchanged and that the median case returns the conditional mean. No Monte Carlo enters the value.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate of the conditional quantile at $x_0$. Proposed comparators with identical inputs: l1-penalized quantile regression at $\tau = 0.3$ with a tuning grid selected on a held-out split; the same estimator with an oracle active set; and ordinary quantile regression on all twelve covariates, which is expected to overfit. The oracle-set version is a diagnostic, not a fair competitor for reporting.
- **Scoring and replication.** Attempt 500 independent tables at $n = 400$, shared across methods. Report bias, RMSE, the probability of exact support recovery and the fraction of runs that fail to converge, with Monte Carlo uncertainty. Count non-finite, non-converged or timed-out fits as failures out of all attempts and report valid-result denominators. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The source article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=128, seed=1729)`, and check thirteen equal-length columns, finite values and an empirical correlation near 0.5 between adjacent covariates; then compare `truth.py` with the derivation and run `verify.py`. Seed 1729 is public, not a protected evaluation seed.
