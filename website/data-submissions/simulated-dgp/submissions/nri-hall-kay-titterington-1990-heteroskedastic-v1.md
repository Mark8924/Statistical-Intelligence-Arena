# Heteroskedastic nonparametric regression: a smooth mean with a linear variance function

## Research question

- **Primary domain.** `nonparametric_regression`
- **Keywords.** Heteroskedasticity; Difference-based variance; Smooth mean; Seasonal shape
- **Question and intended use.** Estimate the conditional mean at one covariate value when the noise variance increases linearly with the covariate, so weighted and unweighted smoothers differ. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a conditional mean under pronounced heteroskedasticity. An unweighted smoother is inefficient and, with a global bandwidth, biased; a variance-adaptive smoother improves on it. The case also exposes the mean-versus-variance confusion: a method that estimates the variance by differencing must not let the mean curvature leak into the estimate.

## Study design and data source

- **Motivation and references.** [Hall, P., Kay, J. W. and Titterington, D. M. (1990). Asymptotically optimal difference-based estimation of variance in nonparametric regression. Biometrika 77(3), 521-528. DOI: 10.1093/biomet/77.3.521.](https://doi.org/10.1093/biomet/77.3.521), which derives asymptotically optimal difference sequences for estimating the error variance when the mean is unknown, under a **homoscedastic** error law. The source supports the unknown-mean noise separation problem, not a heteroscedastic design: its estimand is $\sigma^2$ and its model holds the variance constant. Two changes are declared here. The registered target is the conditional mean $m(x_0)$, because the NRI scope asks for a conditional mean or a classification probability rather than a variance; and the error variance is allowed to vary linearly with the covariate, an extension the source does not cover. The mean and variance functions, the query point and the sample sizes are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows with a covariate uniform on the unit interval. The noise standard deviation rises from 0.3 at the left edge to 1.2 at the right edge. Proposed smoke-check size n = 200 and benchmark size n = 1000 are editorial choices.

## DAG and identification

- **Variables and causal structure.** `X` is the observed covariate and `Y` the observed outcome. The mean is a periodic function and the conditional standard deviation is linear in the covariate, so the signal-to-noise ratio falls across the support.
- **DAG edges.** `X -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) a smooth conditional mean; (iii) the conditional variance is a known smooth function of the covariate, here linear in its standard deviation; (iv) the conditional variance is bounded away from zero, so no degenerate region exists. The variance function is declared in the config and is not exported to methods.

```mermaid
flowchart LR
  X["X (continuous covariate)"]
  Y["Y (outcome)"]
  X --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X` and `Y`. The mean function, the variance function and the noise realisations are not exported.
- **Draw order and scenarios.** Draw `X` uniform, compute the conditional standard deviation, draw a standard normal, then form `Y`. One scenario is registered.

### Structural equations

- **Structural parents.** `X -> Y`

```math
X \sim \mathrm{Uniform}(0,1), \qquad m(x) = 2.0 + 1.5\sin(2\pi x), \qquad s(x) = 0.3 + 0.9x
```

```math
\epsilon \sim \mathrm{Normal}(0,1), \quad \epsilon \perp X, \qquad Y = m(X) + s(X)\,\epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X$ | Observed covariate | Uniform(0,1); exported as `X`. |
| $Y$ | Observed outcome | $m(X) + s(X)\epsilon$; exported as `Y`. |
| $m$ | Conditional mean | $2.0 + 1.5\sin(2\pi x)$; one full period on the support. |
| $s$ | Conditional standard deviation | $0.3 + 0.9x$, ranging from $0.3$ to $1.2$; the conditional variance is $s(x)^2$. |
| $\epsilon$ | Standardised disturbance | Independent standard normal, independent of $X$; never exported. |
| $x_0$ | Query point | $0.6$. |
| $n, i$ | Table size and row index | Public check $n = 200$; proposed benchmark $n = 1000$. |

## Data-generating process and estimand

- **Estimand.** Conditional mean. $\theta = m(0.6) = 2.0 + 1.5\sin(1.2\pi) = 2.0 - 0.881678 = 1.118322$.
- **Truth check.** Analytic evaluation at $x_0 = 0.6$, giving $1.118322$. The verifier re-evaluates the sine through the shifted-cosine identity, checks the two exact extrema $m(0.25) = 3.5$ and $m(0.75) = 0.5$, checks that the variance function is strictly positive on the support, and checks that the target is independent of the variance function, which is what separates the mean target from a variance target.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate of the conditional mean at $x_0$, optionally with a 95% interval, and for methods that produce one, an estimate of the variance function. Proposed comparators: unweighted local-linear smoothing with a global bandwidth; variance-weighted local-linear smoothing; and a difference-based variance estimate combined with a weighted smoother. All use identical columns.
- **Scoring and replication.** Attempt 1000 tables at $n = 1000$, shared across methods. Report bias and RMSE for the conditional mean, empirical coverage and interval length at the nominal 95% level, and the integrated squared error of the variance estimate where available. Count failed fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=200, seed=1729)`, and check two equal-length columns with `X` inside [0, 1] and a residual spread that increases with `X`; then compare `truth.py` and run `verify.py`.
