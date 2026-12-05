# Conditional quantile at a fixed covariate profile under a covariate-dependent error scale

## Research question

- **Primary domain.** `quantile`
- **Keywords.** Linear quantile regression; Heteroskedastic errors; Conditional quantile at a fixed query point
- **Question and intended use.** Estimate the scalar conditional 0.75-quantile of a continuous outcome at one fixed covariate profile. This is a candidate for evaluation, not a teaching example; scientific acceptance is pending.
- **Behavior under test.** Recover a level-tau conditional quantile when the disturbance scale, not only its location, depends on the covariates. A method that fits only a conditional mean, or that assumes a constant error scale, cannot reproduce the target, so the case separates scale-sensitive quantile estimators from location-only fits. Single-profile quantile estimates are routinely reported in applied work, which is why the target is a scalar at a declared profile rather than the whole process.

## Study design and data source

- **Motivation and references.** [Volgushev, S., Chao, S.-K. and Cheng, G. (2019). Distributed inference for quantile regression processes. The Annals of Statistics 47(3), 1634-1662. DOI: 10.1214/18-AOS1730.](https://doi.org/10.1214/18-AOS1730), Section 5, the numerical experiments, which use a correctly specified linear model with i.i.d. N(0, 0.01) errors (constant scale); the covariate-dependent error scale kept here is the location-scale model (S.9.2) of Section S.9.2 in the supplement, where the error is multiplied by 1 + z'X. The source supports the mechanism family and the estimation problem. The numeric coefficient grid, the query point, the level and the Gaussian error law are introduced here as declared scenario settings and do not reproduce any reported paper figure.
- **Population and sampling.** Independent individuals; i.i.d. rows with three observed covariates. Proposed public smoke-check size n = 128 and proposed benchmark size n = 500 are editorial choices. No clustering, panel structure or machine index is encoded: distributed aggregation is an estimator-side operation, and the collection interface accepts scalar numeric tables only.

## DAG and identification

- **Variables and causal structure.** `X1`, `X2` and `X3` are observed covariates, and `Y` is the observed continuous outcome. There is no treatment, no latent variable and no missingness; the target is a functional of the observed-data law, so no causal identification assumption is invoked and the diagram shows conditional dependence only.
- **DAG edges.** `X1 -> Y, X2 -> Y, X3 -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) a strictly positive conditional scale at the query point; (iii) a continuous error law, so the conditional quantile is unique; (iv) the query point is interior to the support. No unconfoundedness, exclusion or positivity assumption is needed, because the target is not causal. The stress is scale heterogeneity, not identification failure.

```mermaid
flowchart LR
  X1["X1 (continuous covariate)"]
  X2["X2 (binary covariate)"]
  X3["X3 (continuous covariate)"]
  Y["Y (outcome)"]
  X1 --> Y
  X2 --> Y
  X3 --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X1`, `X2`, `X3`, `Y` are given to every method. No latent error, conditional scale, conditional mean, oracle quantile or reference value is exported.
- **Draw order and scenarios.** Draw `X1`, then `X2`, then `X3`, then the independent standard-normal disturbance, then `Y`. All draws are at the row level and independent across rows; no parameter is redrawn per table. Two scenarios are registered: `original` (heteroskedastic scale, tau = 0.75) and `median_homoskedastic_limit` (scale dependence switched off, tau = 0.5), the latter a verification control for the same mechanism rather than a new family.

### Structural equations

- **Structural parents.** `X1 -> Y, X2 -> Y, X3 -> Y`

```math
X_1 \sim \mathrm{Uniform}(0,1), \qquad X_2 \sim \mathrm{Bernoulli}(0.45), \qquad X_3 \sim \mathrm{Normal}(0,1), \qquad X_1 \perp X_2 \perp X_3
```

```math
m(X) = 1.0 + 1.5X_1 - 0.8X_2 + 0.6X_3, \qquad s(X) = 0.5 + 0.75X_1 + 0.25\lvert X_3 \rvert
```

```math
\epsilon \sim \mathrm{Normal}(0,1), \quad \epsilon \perp X, \qquad Y = m(X) + 1.0 \, s(X) \, \epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X_1, X_2, X_3$ | Observed covariates | Uniform(0,1); Bernoulli(0.45); Normal(0,1); mutually independent; exported as `X1`, `X2`, `X3`. |
| $Y$ | Observed outcome | Continuous; $Y = m(X) + 1.0\,s(X)\epsilon$; exported as `Y`. |
| $m(X)$ | Conditional mean function | $1.0 + 1.5X_1 - 0.8X_2 + 0.6X_3$. |
| $s(X)$ | Conditional scale function | $0.5 + 0.75X_1 + 0.25\lvert X_3\rvert$; strictly positive on the support, minimum $0.5$ at $X_1 = 0, X_3 = 0$. |
| $\epsilon$ | Standardised disturbance | Independent standard normal per row, independent of $X$; never exported. |
| $x_0$ | Query point | $(0.4, 1, 0.2)$ on the $(X_1, X_2, X_3)$ coordinates; interior to the support. |
| $\tau$ | Quantile level | $0.75$ in `original`; $0.5$ in the `median_homoskedastic_limit` control. |
| $\beta$ | Mean coefficients | $(1.0, 1.5, -0.8, 0.6)$ on $(1, X_1, X_2, X_3)$; declared calibration. |
| $\gamma$ | Scale coefficients | $(0.5, 0.75, 0.25)$ on $(1, X_1, \lvert X_3\rvert)$; declared calibration. |
| $\sigma_\epsilon$ | Disturbance multiplier | $1.0$. |
| $n, i$ | Table size and row index | $i = 1, \ldots, n$; public check $n = 128$; proposed benchmark $n = 500$. |

## Data-generating process and estimand

- **Estimand.** Conditional quantile. $\theta = Q_\tau(Y \mid X = x_0) = m(x_0) + s(x_0)\,\Phi^{-1}(\tau)$ on the outcome scale, at the fixed profile $x_0 = (0.4, 1, 0.2)$ and $\tau = 0.75$. This is the population functional, not the realised sample quantile.
- **Truth check.** Analytic: $m(x_0) = 0.92$ and $s(x_0) = 0.85$, so $\theta = 0.92 + 0.85\Phi^{-1}(0.75) = 1.4933162876666697$. An independent route builds the conditional CDF with `math.erf` and inverts it by bisection, and additionally checks $F(F^{-1}(\tau)) = \tau$ to 1e-12, median symmetry, the homoskedastic limit and monotonicity in $\tau$. No Monte Carlo enters the reference value, so the reported numerical error is a floating-point allowance of 1e-12 rather than a simulation error.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate of the conditional quantile at $x_0$, optionally with a 95% interval. Proposed comparators on identical observed inputs: linear quantile regression at $\tau = 0.75$; a local-linear conditional quantile smoother evaluated at $x_0$; and a location-only baseline that rescales residuals by a constant error scale, which should show bias.
- **Scoring and replication.** Attempt 1000 independent tables at $n = 500$, using the same tables for every method. Report bias, RMSE, empirical coverage and average interval length at the nominal 95% level, with Monte Carlo uncertainty. Count every errored, non-finite or missing estimate as a failure out of all attempts and report valid-result denominators per metric. Scenarios are not pooled with other mechanisms. No performance result is claimed here: this is an unexecuted editorial plan.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The source article is cited by DOI and is not redistributed; any later link follows the maintainers' sharing terms.
- **Reproduction and protected materials.** In an isolated Python 3.10+ environment, read `config.json` scenario `original`, call `generator.generate(config, n=128, seed=1729)`, and check four equal-length observed columns, integer-valued `X2` in {0, 1}, finite values and `X1` inside [0, 1]; then compare `truth.py` with the derivation above and run `verify.py`. Record interpreter versions. Seed 1729 is a public smoke-check seed, not a protected evaluation seed. Held-out coefficient grids, tables and reference values require separate private review.
