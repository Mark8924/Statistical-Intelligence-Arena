# Additive varying-coefficient regression with two covariates and one effect modifier

## Research question

- **Primary domain.** `nonparametric_regression`
- **Keywords.** Varying coefficients; Two covariates; Effect modification; Additive structure
- **Question and intended use.** Estimate the conditional mean at one configuration when two covariates have slopes that are smooth functions of a shared modifier and the intercept is also modifier-dependent. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a conditional mean where two coefficient curves must be separated from a modifier-dependent intercept using only one modifier. Because the intercept curve and the two slope curves are not separately identified without an additive constraint, the case tests whether a method respects the identification convention rather than over-fitting the modifier. The registered target is a single mean value, which is identified regardless of that convention.

## Study design and data source

- **Motivation and references.** [Hastie, T. and Tibshirani, R. (1993). Varying-coefficient models. Journal of the Royal Statistical Society: Series B 55(4), 757-779. DOI: 10.1111/j.2517-6161.1993.tb01939.x.](https://doi.org/10.1111/j.2517-6161.1993.tb01939.x), which develops varying-coefficient models estimated by local scoring and backfitting. The source supports the mechanism and the additive estimation problem. The coefficient curves, the noise level, the configuration and the sample sizes are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows with a modifier uniform on the unit interval and two standard-normal covariates. Proposed smoke-check size n = 200 and benchmark size n = 1000 are editorial choices.

## DAG and identification

- **Variables and causal structure.** `T` is the observed modifier; `X1` and `X2` are observed covariates whose slopes vary with `T`; `Y` is the observed outcome. The intercept is also a function of `T`, so the model is additive in three terms that all depend on the modifier.
- **DAG edges.** `T -> Y, X1 -> Y, X2 -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) the conditional mean is additive in an intercept curve and two coefficient curves, all functions of the shared modifier; (iii) homoskedastic Gaussian noise; (iv) the modifier density is positive near the query value. The additive form is a modelling restriction used to identify the curves separately; the registered target does not depend on it.

```mermaid
flowchart LR
  T["T (continuous modifier)"]
  X1["X1 (continuous covariate)"]
  X2["X2 (continuous covariate)"]
  Y["Y (outcome)"]
  T --> Y
  X1 --> Y
  X2 --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `T`, `X1`, `X2`, `Y`. The coefficient curves and the noise are not exported.
- **Draw order and scenarios.** Draw `T` uniform, then `X1` and `X2` independently standard normal, then the Gaussian disturbance, then `Y`. One scenario is registered.

### Structural equations

- **Structural parents.** `T -> Y, X1 -> Y, X2 -> Y`

```math
T \sim \mathrm{Uniform}(0,1), \qquad X_1, X_2 \overset{\mathrm{iid}}{\sim} \mathrm{Normal}(0,1), \qquad T \perp (X_1, X_2)
```

```math
a_0(t) = 1.0 + 0.8t, \qquad a_1(t) = 1.5 - 0.5t, \qquad a_2(t) = 0.7t^{2}
```

```math
\epsilon \sim \mathrm{Normal}(0,1), \quad \epsilon \perp (T, X_1, X_2), \qquad Y = a_0(T) + a_1(T)X_1 + a_2(T)X_2 + \epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $T$ | Modifier | Uniform(0,1); exported as `T`. |
| $X_1, X_2$ | Covariates | Independent standard normal; exported as `X1`, `X2`. |
| $Y$ | Outcome | $a_0(T) + a_1(T)X_1 + a_2(T)X_2 + \epsilon$. |
| $a_0$ | Intercept curve | $1.0 + 0.8t$; at $t = 0.4$ this is $1.32$. |
| $a_1$ | First slope curve | $1.5 - 0.5t$; at $t = 0.4$ this is $1.3$. |
| $a_2$ | Second slope curve | $0.7t^2$; at $t = 0.4$ this is $0.112$. |
| $\epsilon$ | Disturbance | Independent standard normal; never exported. |
| $(t_0, x_0)$ | Query configuration | $t_0 = 0.4$ and $x_0 = (0.5, -0.5)$. |
| $n, i$ | Table size and row index | Public check $n = 200$; proposed benchmark $n = 1000$. |

## Data-generating process and estimand

- **Estimand.** Conditional mean. $\theta = a_0(0.4) + a_1(0.4)(0.5) + a_2(0.4)(-0.5) = 1.32 + 0.65 - 0.056 = 1.914$.
- **Truth check.** Analytic evaluation of the three curves at $t_0 = 0.4$ combined with $x_0$, giving $1.914$. The verifier checks the endpoint $t = 0$ where the second slope curve vanishes and the mean reduces to $a_0(0) + a_1(0)x_{01} = 1 + 0.75 = 1.75$, checks exact affine dependence on each covariate at shifted values, and checks the analytic derivative with respect to the modifier against a central difference.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate at the configuration, optionally with a 95% interval. Proposed comparators: a constant-coefficient regression on `T`, `X1`, `X2` with interactions in `T`; a varying-coefficient fit with two coefficient curves; and a three-dimensional smoother in `(T, X1, X2)`. All use identical columns.
- **Scoring and replication.** Attempt 1000 tables at $n = 1000$, shared across methods. Report bias, RMSE, empirical coverage and interval length at the nominal 95% level, and the mean integrated squared error of the estimated coefficient curves where available. Count failed fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=200, seed=1729)`, and check four equal-length columns with `T` inside [0, 1]; then compare `truth.py` and run `verify.py`.
