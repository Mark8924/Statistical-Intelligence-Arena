# Additive quantile regression with smooth nonlinear components at a fixed profile

## Research question

- **Primary domain.** `quantile`
- **Keywords.** Additive quantile regression; Nonlinear components; Series and kernel smoothing
- **Question and intended use.** Estimate the conditional 0.6-quantile at one fixed profile when each covariate enters through its own smooth univariate function. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a non-median conditional quantile when the covariate effect is additive but nonlinear in every coordinate. A linear quantile fit is biased at the registered profile, and a fully nonparametric fit in three dimensions is inefficient, so the case discriminates between additive and unstructured approaches.

## Study design and data source

- **Motivation and references.** [Horowitz, J. L. and Lee, S. (2005). Nonparametric estimation of an additive quantile regression model. Journal of the American Statistical Association 100(472), 1238-1249. DOI: 10.1198/016214505000000583.](https://doi.org/10.1198/016214505000000583), simulation study of an additive quantile regression model with smooth univariate components. The source supports the additive mechanism and the estimation problem. The particular component functions, the level and the query point are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows, three covariates uniform on the unit interval and mutually independent. Proposed smoke-check size n = 128 and benchmark size n = 500 are editorial choices.

## DAG and identification

- **Variables and causal structure.** `X1`, `X2` and `X3` are observed covariates entering additively through `f1`, `f2` and `f3`; `Y` is the observed outcome. No interaction term exists, which is the structural restriction the additive model imposes and the property the case tests.
- **DAG edges.** `X1 -> Y, X2 -> Y, X3 -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) the conditional quantile is additive in the three covariates with no interaction; (iii) a continuous error law with a level-independent scale; (iv) the query point lies inside the support and away from the boundary. Additivity is an assumption of the target definition, not a claim that the analyst knows the component shapes.

```mermaid
flowchart LR
  X1["X1 (continuous covariate)"]
  X2["X2 (continuous covariate)"]
  X3["X3 (continuous covariate)"]
  Y["Y (outcome)"]
  X1 --> Y
  X2 --> Y
  X3 --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X1`, `X2`, `X3`, `Y`. The component functions and the residual law are not exported.
- **Draw order and scenarios.** Draw the three covariates independently, then the standard-normal disturbance, then `Y`. One scenario is registered; the level and query point are fixed across tables.

### Structural equations

- **Structural parents.** `X1 -> Y, X2 -> Y, X3 -> Y`

```math
X_1, X_2, X_3 \overset{\mathrm{iid}}{\sim} \mathrm{Uniform}(0,1)
```

```math
f_1(x) = 2x, \qquad f_2(x) = 3\left(x - \tfrac{1}{2}\right)^{2}, \qquad f_3(x) = \sin(2\pi x)
```

```math
\epsilon \sim \mathrm{Normal}(0,1), \quad \epsilon \perp X, \qquad Y = f_1(X_1) + f_2(X_2) + f_3(X_3) + \epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X_1, X_2, X_3$ | Observed covariates | Independent Uniform(0,1); exported as `X1`, `X2`, `X3`. |
| $Y$ | Observed outcome | Additive mean plus Gaussian disturbance; exported as `Y`. |
| $f_1$ | Linear component | $2x$. |
| $f_2$ | Quadratic component | $3(x - 1/2)^2$; convex, minimum zero at the midpoint. |
| $f_3$ | Periodic component | $\sin(2\pi x)$, sine in radians; one full period on the support. |
| $\epsilon$ | Disturbance | Independent standard normal per row; never exported. |
| $x_0$ | Query point | $(0.3, 0.7, 0.2)$; interior to the support. |
| $\tau$ | Quantile level | $0.6$. |
| $n, i$ | Table size and row index | $i = 1, \ldots, n$; public check $n = 128$; proposed benchmark $n = 500$. |

## Data-generating process and estimand

- **Estimand.** Conditional quantile. $\theta = Q_{0.6}(Y \mid X = x_0) = f_1(0.3) + f_2(0.7) + f_3(0.2) + \Phi^{-1}(0.6)$ on the outcome scale.
- **Truth check.** Analytic: $f_1(0.3) = 0.6$, $f_2(0.7) = 3(0.2)^2 = 0.12$, $f_3(0.2) = \sin(0.4\pi) = 0.9510565163$, and $\Phi^{-1}(0.6) = 0.2533471031$, so $\theta = 1.9244036194$. The verifier recomputes the periodic component through the shifted-cosine identity $\sin(2\pi x) = \cos(2\pi(x - 1/4))$, checks the median case returns the additive sum with no residual term, and checks monotonicity in the level.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate at $x_0$, optionally with a 95% interval. Proposed comparators: linear quantile regression at $\tau = 0.6$; an additive quantile fit using spline or kernel marginal bases with backfitting; and a three-dimensional local-linear quantile smoother, which is the unstructured benchmark. All use the same observed columns.
- **Scoring and replication.** Attempt 1000 independent tables at $n = 500$, shared across methods. Report bias, RMSE, empirical coverage and interval length at the nominal 95% level, together with a per-component diagnostic on a fixed grid. Count failed fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=128, seed=1729)`, and check four equal-length columns with covariates inside [0, 1] and finite outcomes; then compare `truth.py` and run `verify.py`. Seed 1729 is public, not a protected evaluation seed.
