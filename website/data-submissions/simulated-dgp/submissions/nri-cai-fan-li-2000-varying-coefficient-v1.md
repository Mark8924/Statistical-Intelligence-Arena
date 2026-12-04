# Varying-coefficient regression: a coefficient curve evaluated at one modifier value

## Research question

- **Primary domain.** `nonparametric_regression`
- **Keywords.** Varying coefficients; Effect modification by a continuous index; Coefficient curve; Bias at a smooth point
- **Question and intended use.** Estimate the conditional mean at one profile when the slope on a covariate is itself a smooth function of a second, continuous effect modifier. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a conditional mean produced by a coefficient curve rather than a constant slope. A constant-coefficient regression averages the modifier effect and is biased at the registered profile; a fully bivariate smoother pays an efficiency cost relative to a varying-coefficient fit. The case therefore separates three model classes at a single point.

## Study design and data source

- **Motivation and references.** [Cai, Z., Fan, J. and Li, R. (2000). Efficient estimation and inferences for varying-coefficient models. Journal of the American Statistical Association 95(451), 888-902. DOI: 10.1080/01621459.2000.10474280.](https://doi.org/10.1080/01621459.2000.10474280), which develops local-polynomial estimation and inference for varying-coefficient models with a continuous modifier. The source supports the mechanism and the inference problem. The coefficient curves, the noise level, the profile and the sample sizes are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows. The modifier is uniform on the unit interval, the covariate is standard normal, and the noise is Gaussian with unit standard deviation. Proposed smoke-check size n = 200 and benchmark size n = 1000 are editorial choices.

## DAG and identification

- **Variables and causal structure.** `T` is the observed continuous modifier, `X1` the observed covariate whose slope varies with `T`, and `Y` the observed outcome. The intercept and the slope are both smooth functions of `T`; there is no interaction term in the usual product sense, because the whole coefficient is a function of the modifier.
- **DAG edges.** `T -> Y, X1 -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) the conditional mean is linear in the covariate with coefficients that are smooth functions of the modifier; (iii) homoskedastic Gaussian noise; (iv) the modifier density is bounded away from zero at the query value, so the coefficient curve is estimable there. Condition (ii) is a modelling restriction, not an identification requirement for the conditional mean itself.

```mermaid
flowchart LR
  T["T (continuous modifier)"]
  X1["X1 (continuous covariate)"]
  Y["Y (outcome)"]
  T --> Y
  X1 --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `T`, `X1`, `Y`. The coefficient curves, the noise and the target value are not exported.
- **Draw order and scenarios.** Draw `T` uniform, `X1` standard normal independently, then the Gaussian disturbance, then `Y`. One scenario is registered.

### Structural equations

- **Structural parents.** `T -> Y, X1 -> Y`

```math
T \sim \mathrm{Uniform}(0,1), \qquad X_1 \sim \mathrm{Normal}(0,1), \qquad T \perp X_1
```

```math
a_0(t) = 1.0 + 0.8t^{2}, \qquad a_1(t) = 2.0\sin(\pi t)
```

```math
\epsilon \sim \mathrm{Normal}(0,1), \quad \epsilon \perp (T, X_1), \qquad Y = a_0(T) + a_1(T)X_1 + \epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $T$ | Continuous modifier | Uniform(0,1); exported as `T`. |
| $X_1$ | Covariate | Standard normal; exported as `X1`. |
| $Y$ | Outcome | $a_0(T) + a_1(T)X_1 + \epsilon$; exported as `Y`. |
| $a_0$ | Intercept curve | $1.0 + 0.8t^2$; at $t = 0.3$ this equals $1.072$. |
| $a_1$ | Slope curve | $2.0\sin(\pi t)$; at $t = 0.3$ this equals $1.618034$. |
| $\epsilon$ | Disturbance | Independent standard normal; never exported. |
| $(x_0, t_0)$ | Query point | $x_0 = 0.5$ and $t_0 = 0.3$. |
| $n, i$ | Table size and row index | Public check $n = 200$; proposed benchmark $n = 1000$. |

## Data-generating process and estimand

- **Estimand.** Conditional mean. $\theta = E[Y \mid X_1 = x_0, T = t_0] = a_0(0.3) + a_1(0.3)(0.5) = 1.072 + 0.809017 = 1.881017$.
- **Truth check.** Analytic: the intercept curve contributes $1 + 0.8(0.09) = 1.072$ and the slope curve contributes $2\sin(0.3\pi)(0.5) = 0.809017$. The verifier re-evaluates the sine through the identity $\sin(\pi t) = \cos(\pi(t - 1/2))$, checks exact linearity in $x_0$ by comparing two covariate values, checks the endpoint $t = 0$ where the slope vanishes and the mean equals $a_0(0) = 1$, and checks that the mean stays finite on the whole modifier support.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate at $(x_0, t_0)$, optionally with a 95% interval. Proposed comparators: constant-coefficient regression of `Y` on `X1` and `T`, which is biased here; a varying-coefficient local-linear fit; and a bivariate local-linear smoother in `(T, X1)` as an unstructured benchmark. All use identical columns.
- **Scoring and replication.** Attempt 1000 tables at $n = 1000$, shared across methods. Report bias, RMSE, empirical coverage and interval length at the nominal 95% level, and record the selected bandwidth distribution. Count failed fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=200, seed=1729)`, and check three equal-length columns with `T` inside [0, 1]; then compare `truth.py` and run `verify.py`.
