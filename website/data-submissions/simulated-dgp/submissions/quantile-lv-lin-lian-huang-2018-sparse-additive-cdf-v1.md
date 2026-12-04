# Sparse additive nonparametric model with a conditional distribution-function target

## Research question

- **Primary domain.** `quantile`
- **Keywords.** Sparse additive model; Distribution-function target; Nonlinear components; Eight candidate covariates
- **Question and intended use.** Estimate the conditional probability that the outcome falls below a fixed threshold at one profile, when eight covariates are observed, three enter through nonlinear additive functions and five are inert. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a conditional distribution-function value at a fixed threshold and profile under a sparse additive mean. This exercises the CDF side of distribution inference rather than a quantile level: a method that targets the mean alone, or that includes all eight covariates, does not reproduce the probability. Because the threshold is above the conditional mean, the target sits in the upper part of the conditional law, where smoothness of the estimated components matters most.

## Study design and data source

- **Motivation and references.** [Lv, S., Lin, H., Lian, H. and Huang, J. (2018). Oracle inequalities for sparse additive quantile regression in reproducing kernel Hilbert space. The Annals of Statistics 46(2), 781-813. DOI: 10.1214/17-AOS1567.](https://doi.org/10.1214/17-AOS1567), whose framework is a sparse additive model estimated with a reproducing-kernel penalty. The source supports the sparse additive mechanism. The component functions, the threshold, the query point and the dimension are declared settings of this collection; the CDF-at-threshold target is an adaptation from the source's quantile target.
- **Population and sampling.** Independent individuals; i.i.d. rows with eight independent uniform covariates on the unit interval. Proposed smoke-check size n = 128 and benchmark size n = 500 are editorial choices.

## DAG and identification

- **Variables and causal structure.** `X1` to `X8` are observed covariates. `f1`, `f2` and `f3` act on `X1`, `X2` and `X3`; `X4` to `X8` have identically zero components. `Y` is the observed outcome. The threshold `c` is a fixed constant, not a random variable.
- **DAG edges.** `X1 -> Y, X2 -> Y, X3 -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) the conditional mean is additive with three active components and five exactly zero components; (iii) a Gaussian disturbance of unit scale independent of the covariates; (iv) the threshold lies inside the support of the conditional law, so the probability is strictly between zero and one. The inert covariates are genuinely available to the analyst and are not labelled.

```mermaid
flowchart LR
  X1["X1 (continuous covariate)"]
  X2["X2 (continuous covariate)"]
  X3["X3 (continuous covariate)"]
  X4_to_X8["X4_to_X8 (inert covariates)"]
  Y["Y (outcome)"]
  X1 --> Y
  X2 --> Y
  X3 --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X1` to `X8` and `Y`, plus the fixed threshold `c` supplied in the config rather than as a column. The component functions and the disturbance are not exported.
- **Draw order and scenarios.** Draw eight independent uniform covariates, then the standard-normal disturbance, then `Y`. One scenario is registered; the threshold is fixed across tables.

### Structural equations

- **Structural parents.** `X1 -> Y, X2 -> Y, X3 -> Y`

```math
X_j \overset{\mathrm{iid}}{\sim} \mathrm{Uniform}(0,1), \quad j = 1, \ldots, 8, \qquad f_j \equiv 0 \ \text{for} \ j \ge 4
```

```math
f_1(x) = 1.8\sin(2\pi x), \qquad f_2(x) = 1.2\left(x^{2} - \tfrac{1}{3}\right), \qquad f_3(x) = 0.9\cos(\pi x)
```

```math
m(X) = \sum_{j=1}^{8} f_j(X_j), \qquad \epsilon \sim \mathrm{Normal}(0,1), \quad Y = m(X) + \epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X_j, j$ | Observed covariates | Independent Uniform(0,1); $j = 1, \ldots, 8$. |
| $Y$ | Observed outcome | $m(X) + \epsilon$. |
| $f_1, f_2, f_3$ | Active components | $1.8\sin(2\pi x)$; $1.2(x^2 - 1/3)$; $0.9\cos(\pi x)$. |
| $f_4, \ldots, f_8$ | Inert components | Identically zero, so covariates 4 to 8 are observed but irrelevant. |
| $\epsilon$ | Disturbance | Independent standard normal per row; never exported. |
| $c$ | Threshold | $0.5$, a fixed constant supplied in `config.json`. |
| $x_0$ | Query point | $(0.35, 0.6, 0.45, 0, 0, 0, 0, 0)$. |
| $m(x_0)$ | Conditional mean at the profile | $1.8\sin(0.7\pi) + 1.2(0.36 - 1/3) + 0.9\cos(0.45\pi) = 1.4529\ldots$ computing to $1.6290$ in total. |
| $n, i$ | Table size and row index | Public check $n = 128$; proposed benchmark $n = 500$. |

## Data-generating process and estimand

- **Estimand.** Conditional distribution function at a threshold. $\theta = P(Y \le c \mid X = x_0) = \Phi\left(c - m(x_0)\right)$ with $c = 0.5$ and $m(x_0) = 1.6290$, which gives $\theta \approx 0.1294$. This is a probability on the unit scale, not a quantile level.
- **Truth check.** Analytic: evaluate the three active components at $x_0$, subtract from $c$, and apply the standard-normal CDF through `math.erf`. The verifier re-evaluates the components through alternative identities ($\sin(2\pi x) = \cos(2\pi(x - 1/4))$, $x^2 - 1/3$ in factored form), checks the complement identity $\theta + (1 - \theta) = 1$ computed from the upper tail, checks that adding a constant to every component shifts the probability as predicted, and checks monotonicity in the threshold.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar probability at $(x_0, c)$, optionally with a 95% interval. Proposed comparators: a sparse additive mean fit with the plug-in Gaussian CDF; a linear quantile-regression-based distribution estimate; and a fully additive fit using all eight covariates, which is expected to inflate variance without bias. All use identical columns.
- **Scoring and replication.** Attempt 1000 tables at $n = 500$, shared across methods. Report the probability-scale bias and RMSE, empirical coverage and interval length at the nominal 95% level, and the frequency with which each inert covariate enters the selected model. Count failed fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=128, seed=1729)`, and check nine equal-length columns with covariates inside [0, 1]; then compare `truth.py` and run `verify.py`.
