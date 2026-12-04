# Local linear smoothing at a design boundary: a quadratic mean near the edge of the support

## Research question

- **Primary domain.** `nonparametric_regression`
- **Keywords.** Local linear regression; Boundary bias; Uniform design; Edge of support
- **Question and intended use.** Estimate the conditional mean at a point close to the lower edge of the covariate support, where symmetric kernel weights are truncated. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a conditional mean at a boundary point where local-constant smoothing is first-order biased while local-linear smoothing is not. The case isolates the boundary correction rather than the interior bias-variance trade-off, and it separates estimators that correct for the edge from ones that do not.

## Study design and data source

- **Motivation and references.** [Fan, J. (1992). Design-adaptive nonparametric regression. Journal of the American Statistical Association 87(420), 998-1004. DOI: 10.1080/01621459.1992.10476255.](https://doi.org/10.1080/01621459.1992.10476255), which introduces local linear regression as a design-adaptive smoother with improved boundary behaviour. The source supports the mechanism and the boundary problem. The regression function, the design, the query point and the sample sizes are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows with a covariate uniform on the unit interval. Proposed smoke-check size n = 200 and benchmark size n = 1000 are editorial choices.

## DAG and identification

- **Variables and causal structure.** `X` is the observed covariate and `Y` the observed outcome. The query point is 0.02, close enough to the lower edge that kernel weights extending below zero carry substantial mass and the truncation matters.
- **DAG edges.** `X -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) a smooth conditional mean with bounded second derivative; (iii) homoskedastic Gaussian noise; (iv) the covariate density is bounded away from zero at the boundary, so the design is not sparse there. Condition (iv) is what makes the boundary problem about kernel truncation rather than about density decay.

```mermaid
flowchart LR
  X["X (continuous covariate)"]
  Y["Y (outcome)"]
  X --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X` and `Y`. The regression function and the noise are not exported.
- **Draw order and scenarios.** Draw `X` uniform, then the Gaussian disturbance, then `Y`. One scenario is registered.

### Structural equations

- **Structural parents.** `X -> Y`

```math
X \sim \mathrm{Uniform}(0,1), \qquad \epsilon \sim \mathrm{Normal}(0,1), \quad \epsilon \perp X
```

```math
m(x) = 1.0 + 2.0x + 3.0x^{2}, \qquad Y = m(X) + \epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X$ | Observed covariate | Uniform(0,1); exported as `X`. |
| $Y$ | Observed outcome | $m(X) + \epsilon$; exported as `Y`. |
| $m$ | Regression function | $1.0 + 2.0x + 3.0x^2$, with $m'' = 6$ everywhere. |
| $x_0$ | Query point | $0.02$, the twentieth part of the way into the support. |
| $\epsilon$ | Disturbance | Independent standard normal; never exported. |
| $n, i$ | Table size and row index | Public check $n = 200$; proposed benchmark $n = 1000$. |

## Data-generating process and estimand

- **Estimand.** Conditional mean at the boundary-adjacent point. $\theta = m(0.02) = 1.0 + 0.04 + 0.0012 = 1.0412$.
- **Truth check.** Analytic by direct evaluation, giving $1.0412$. The verifier checks three exact anchors that fix the polynomial: $m(0) = 1$ at the edge, $m(1) = 6$ at the opposite edge, and the second difference $m(x_0 + h) - 2m(x_0) + m(x_0 - h) = 6h^{2}$ for the constant curvature. It also checks that the analytic first derivative at the boundary equals the quadratic coefficient sum.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate at $x_0$, optionally with a 95% interval. Proposed comparators: local-constant (Nadaraya-Watson) smoothing with the same bandwidth, expected to be first-order biased here; local-linear smoothing; local-quadratic smoothing; and a global quadratic least-squares fit. All use identical columns.
- **Scoring and replication.** Attempt 1000 tables at $n = 1000$, shared across methods. Report bias, RMSE, empirical coverage and interval length at the nominal 95% level at the boundary point, and the same metrics at an interior point such as 0.5 for contrast. Count failed fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=200, seed=1729)`, and check two equal-length columns with `X` inside [0, 1] and a minimum below 0.01; then compare `truth.py` and run `verify.py`.
