# Generalized partially linear single-index regression at one covariate configuration

## Research question

- **Primary domain.** `nonparametric_regression`
- **Keywords.** Single index; Partially linear model; Dimension reduction; Odd link function
- **Question and intended use.** Estimate the conditional mean at one configuration when two covariates enter through an unknown univariate link of a linear index and two further covariates enter linearly. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a conditional mean that combines a dimension-reduced nonlinear part with an exactly linear part. An additive model in the original covariates is misspecified here because the index mixes two covariates inside a nonlinear link; a fully nonparametric fit in four dimensions is inefficient. The case separates single-index, additive and unstructured approaches at a point where the index is close to zero, so the linear part dominates and errors in the index propagate weakly.

## Study design and data source

- **Motivation and references.** [Carroll, R. J., Fan, J., Gijbels, I. and Wand, M. P. (1997). Generalized partially linear single-index models. Journal of the American Statistical Association 92(438), 477-489. DOI: 10.1080/01621459.1997.10474001.](https://doi.org/10.1080/01621459.1997.10474001), which develops estimation for models with a single-index nonlinear component and a linear component. The source supports the mechanism and the estimation problem. The index weights, link function, linear coefficients, profile and sample sizes are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows. Four covariates: two standard normal covariates that enter the index, one standard normal and one binary covariate that enter linearly. Proposed smoke-check size n = 200 and benchmark size n = 1000 are editorial choices.

## DAG and identification

- **Variables and causal structure.** `X1` and `X2` enter only through the index `eta = 0.6 X1 + 0.8 X2`; `Z1` and `Z2` enter linearly; `Y` is the observed outcome. The index weights are identifiable only up to scale, so the registered normalisation has unit norm.
- **DAG edges.** `X1 -> Y, X2 -> Y, Z1 -> Y, Z2 -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) the conditional mean is `g(alpha'X) + Z'gamma` with `g` unknown but smooth and `alpha` of unit norm; (iii) homoskedastic Gaussian noise; (iv) the index density is positive near the query configuration. Condition (ii) is the modelling restriction under test, not an identification requirement for the conditional mean.

```mermaid
flowchart LR
  X1["X1 (index covariate)"]
  X2["X2 (index covariate)"]
  Z1["Z1 (linear covariate)"]
  Z2["Z2 (binary linear covariate)"]
  Y["Y (outcome)"]
  X1 --> Y
  X2 --> Y
  Z1 --> Y
  Z2 --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X1`, `X2`, `Z1`, `Z2`, `Y`. The index, the link function and the coefficients are not exported.
- **Draw order and scenarios.** Draw the two index covariates, the two linear covariates, then the Gaussian disturbance, then `Y`. One scenario is registered.

### Structural equations

- **Structural parents.** `X1 -> Y, X2 -> Y, Z1 -> Y, Z2 -> Y`

```math
X_1, X_2, Z_1 \overset{\mathrm{iid}}{\sim} \mathrm{Normal}(0,1), \qquad Z_2 \sim \mathrm{Bernoulli}(0.5)
```

```math
\eta = \alpha^{\top}X = 0.6X_1 + 0.8X_2, \qquad g(u) = 1.5u + 0.8u^{3}, \qquad g(-u) = -g(u)
```

```math
\epsilon \sim \mathrm{Normal}(0,1), \quad \epsilon \perp (X, Z), \qquad Y = g(\eta) + 0.7Z_1 - 0.4Z_2 + \epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X_1, X_2$ | Index covariates | Independent standard normal. |
| $Z_1, Z_2$ | Linear covariates | Standard normal and Bernoulli(0.5); independent of the index covariates. |
| $\alpha$ | Index weights | $(0.6, 0.8)$, of unit norm; the scale normalisation is part of the model statement. |
| $\eta$ | Index | $\alpha^{\top}X$; a scalar summary of the two index covariates. |
| $g$ | Link function | $1.5u + 0.8u^3$, an odd cubic; at $u = -0.1$ it equals $-0.1508$. |
| $\gamma$ | Linear coefficients | $(0.7, -0.4)$ on $(Z_1, Z_2)$. |
| $\epsilon$ | Disturbance | Independent standard normal; never exported. |
| $(x_0, z_0)$ | Query configuration | $x_0 = (0.5, -0.5)$ and $z_0 = (1, 1)$. |
| $n, i$ | Table size and row index | Public check $n = 200$; proposed benchmark $n = 1000$. |

## Data-generating process and estimand

- **Estimand.** Conditional mean. $\theta = E[Y \mid X = x_0, Z = z_0] = g(-0.1) + 0.7 - 0.4 = -0.1508 + 0.3 = 0.1492$, where the index at the query configuration is $-0.1$.
- **Truth check.** Analytic: the index is $0.6(0.5) + 0.8(-0.5) = -0.1$, the link value is $1.5(-0.1) + 0.8(-0.001) = -0.1508$, and the linear part is $0.3$. The verifier checks the oddness identity $g(-u) = -g(u)$ at the query index, checks that the mean at a zero index equals the linear part exactly, checks exact affine dependence on `Z1` and `Z2` at shifted values, and checks monotonicity of `g`.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate at the configuration, optionally with a 95% interval. Proposed comparators: an additive model in the four original covariates, which is misspecified; a single-index fit with an estimated index; and a four-dimensional local-linear smoother as an unstructured benchmark. All use identical columns.
- **Scoring and replication.** Attempt 1000 tables at $n = 1000$, shared across methods. Report bias, RMSE, empirical coverage and interval length at the nominal 95% level, and record the estimated index direction error. Count failed fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=200, seed=1729)`, and check five equal-length columns with `Z2` binary; then compare `truth.py` and run `verify.py`.
