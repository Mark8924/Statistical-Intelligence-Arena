# Local smoothing under strong curvature: conditional mean of a periodic regression function

## Research question

- **Primary domain.** `nonparametric_regression`
- **Keywords.** Local polynomial smoothing; Bandwidth selection; Curvature-driven bias; Periodic regression function
- **Question and intended use.** Estimate the conditional mean at one profile when the regression function alternates between high-curvature and near-linear regions. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a conditional mean where the local curvature varies sharply with the covariate. Bandwidth rules tuned for average curvature over-smooth near the peaks and under-smooth near the crossings, so the case separates global plug-in rules from local or curvature-aware ones. The target sits where curvature is largest, which is where the bias-variance trade-off is least forgiving.

## Study design and data source

- **Motivation and references.** [Loader, C. R. (1999). Bandwidth selection: classical or plug-in? The Annals of Statistics 27(2), 415-438. DOI: 10.1214/aos/1018031201.](https://doi.org/10.1214/aos/1018031201), which compares classical and plug-in bandwidth rules for local likelihood and local regression estimators. The source supports the mechanism class and the bandwidth-selection problem. The regression function, the noise level, the query point and the sample sizes are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows with one uniform covariate on the unit interval and Gaussian noise of standard deviation 0.5. Proposed smoke-check size n = 200 and benchmark size n = 1000 are editorial choices.

## DAG and identification

- **Variables and causal structure.** `X` is the observed covariate and `Y` the observed outcome. The regression function has two full periods on the unit interval, so curvature is high near the peaks and near zero at the crossings.
- **DAG edges.** `X -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) a smooth conditional mean with a bounded second derivative; (iii) homoskedastic Gaussian noise, so the conditional mean is the conditional median and the target is unambiguous; (iv) the query point is interior and away from the design boundary, so boundary bias is not the feature under study. Boundary behaviour is covered by a separate entry.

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
X \sim \mathrm{Uniform}(0,1), \qquad \epsilon \sim \mathrm{Normal}(0, 0.25), \quad \epsilon \perp X
```

```math
m(x) = 1.0 + 2.0x + 1.5\sin(4\pi x), \qquad Y = m(X) + \epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X$ | Observed covariate | Uniform(0,1); exported as `X`. |
| $Y$ | Observed outcome | $m(X) + \epsilon$; exported as `Y`. |
| $m$ | Regression function | $1.0 + 2.0x + 1.5\sin(4\pi x)$, two full periods on the unit interval. |
| $m''$ | Curvature | $-24\pi^2\sin(4\pi x)$, magnitude up to $24\pi^2 \approx 236.9$. |
| $\sigma$ | Noise standard deviation | $0.5$, so the noise variance is $0.25$. |
| $\epsilon$ | Disturbance | Independent normal; never exported. |
| $x_0$ | Query point | $0.3$, near a peak of magnitude and curvature. |
| $n, i$ | Table size and row index | Public check $n = 200$; proposed benchmark $n = 1000$. |

## Data-generating process and estimand

- **Estimand.** Conditional mean. $\theta = m(x_0) = 1.0 + 2.0(0.3) + 1.5\sin(1.2\pi) = 0.718322$ at $x_0 = 0.3$, on the outcome scale.
- **Truth check.** Analytic evaluation of the closed-form regression function at $x_0$, giving $0.718322$. The verifier re-evaluates the periodic term through the shifted-cosine identity, checks the analytic derivative $m'(x_0) = 2.0 + 6\pi\cos(1.2\pi)$ against a central difference, checks the closed-form curvature against a second difference, and checks the two points where the sine term attains its extrema exactly.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate at $x_0$, optionally with a 95% interval. Proposed comparators: local-linear regression with a global plug-in bandwidth; local-linear regression with a curvature-aware local bandwidth; local quadratic regression; and a spline fit with a single global smoothing parameter. All use identical columns.
- **Scoring and replication.** Attempt 1000 tables at $n = 1000$, shared across methods. Report bias, RMSE, empirical coverage and interval length at the nominal 95% level, and record the selected bandwidth distribution. Count failed fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=200, seed=1729)`, and check two equal-length columns with `X` inside [0, 1]; then compare `truth.py` and run `verify.py`.
