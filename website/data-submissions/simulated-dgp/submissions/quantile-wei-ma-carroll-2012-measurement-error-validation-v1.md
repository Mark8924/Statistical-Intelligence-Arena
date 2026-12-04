# Quantile regression with an error-prone covariate and a validation subsample

## Research question

- **Primary domain.** `quantile`
- **Keywords.** Measurement error; Validation subsample; Attenuation; Conditional quantile
- **Question and intended use.** Estimate the conditional 0.6-quantile at one profile when one covariate is observed with classical measurement error for every row but measured exactly on a validation subsample. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a conditional quantile that is defined on the true covariate when most rows carry only a noisy surrogate. Substituting the surrogate for the truth attenuates the slope and moves the target; ignoring the validation subsample removes the only route to the correction. The case separates measurement-error-aware estimators from naive substitution and from complete-case analysis that discards the bulk of the data.

## Study design and data source

- **Motivation and references.** [Wei, Y., Ma, Y. and Carroll, R. J. (2012). Multiple imputation in quantile regression. Biometrika 99(2), 423-438. DOI: 10.1093/biomet/ass007.](https://doi.org/10.1093/biomet/ass007), which considers quantile regression when some covariates are missing at random and proposes a multiple imputation estimator, with an application to two error-prone dietary intake measures. The source supports the partially observed covariate plus auxiliary information design and the target on the true covariate. It does not supply the classical additive error law used here to link the surrogate to the true covariate, and no imputation or shrinkage step is implemented; both of those are declared adaptations. The error variance, validation fraction, coefficients, level and profile are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows. The true covariate is standard normal, the surrogate adds independent Gaussian error, and the validation indicator is an independent Bernoulli draw with probability 0.4. Proposed smoke-check size n = 128 and benchmark size n = 1000, because the validation subsample is small by construction.

## DAG and identification

- **Variables and causal structure.** `X1` is the true covariate: it is observed exactly only when `V = 1`. `W` is the error-prone surrogate available on every row. `X2` is a binary covariate observed exactly. `Y` is the outcome. `V` is the validation indicator. On rows with `V = 0` the column `X1` holds the finite placeholder `0.0`, which means 'not observed' and must be masked by methods using `V`.
- **DAG edges.** `X1 -> Y, X2 -> Y, X1 -> W`
- **Assumptions.** (i) i.i.d. rows; (ii) classical measurement error: `W = X1 + U` with `U` independent of `X1`, `X2` and the outcome disturbance; (iii) the validation indicator is independent of all variables, so the validation subsample is a random sample; (iv) the conditional quantile is evaluated at the true covariate value. The placeholder convention is part of the interface, not a modelling assumption.

```mermaid
flowchart LR
  X1["X1 (true covariate)"]
  X2["X2 (binary covariate)"]
  W["W (error-prone surrogate)"]
  V["V (validation indicator)"]
  Y["Y (outcome)"]
  X1 --> Y
  X2 --> Y
  X1 --> W
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `W`, `X1`, `X2`, `V`, `Y`. `X1` equals the true value when `V = 1` and the placeholder `0.0` when `V = 0`. The measurement error and the quantile are not exported.
- **Draw order and scenarios.** Draw `X1` and `X2`, then the outcome disturbance and the measurement error, then `W`, then the validation indicator, then mask `X1` where `V = 0`. One scenario is registered.

### Structural equations

- **Structural parents.** `X1 -> Y, X2 -> Y, X1 -> W`

```math
X_1 \sim \mathrm{Normal}(0,1), \quad X_2 \sim \mathrm{Bernoulli}(0.5), \quad X_1 \perp X_2
```

```math
W = X_1 + U, \qquad U \sim \mathrm{Normal}(0, 0.36), \quad U \perp (X_1, X_2, \epsilon)
```

```math
Y = 1.0 + 2.0X_1 - 0.5X_2 + \epsilon, \qquad \epsilon \sim \mathrm{Normal}(0,1)
```

```math
V \sim \mathrm{Bernoulli}(0.4), \quad V \perp (X_1, X_2, W, Y), \qquad X_1^{\mathrm{obs}} = V X_1
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X_1$ | True covariate | Standard normal; exported as `X1` on validated rows and as the placeholder 0.0 elsewhere. |
| $W$ | Surrogate | $X_1 + U$; exported as `W` on every row. |
| $U$ | Measurement error | Normal with variance 0.36; never exported. |
| $X_2$ | Binary covariate | Bernoulli(0.5); exported as `X2`. |
| $V$ | Validation indicator | Bernoulli(0.4); exported as `V` in {0, 1}. |
| $Y$ | Outcome | $1.0 + 2.0X_1 - 0.5X_2 + \epsilon$. |
| $\epsilon$ | Outcome disturbance | Independent standard normal; never exported. |
| $x_0$ | Query point | $X_1 = 0.5$ and $X_2 = 1$. |
| $\tau$ | Quantile level | $0.6$. |
| $n, i$ | Table size and row index | Public check $n = 128$; proposed benchmark $n = 1000$. |

## Data-generating process and estimand

- **Estimand.** Conditional quantile on the true covariate. $\theta = Q_{0.6}(Y \mid X_1 = 0.5, X_2 = 1) = 1.0 + 1.0 - 0.5 + \Phi^{-1}(0.6) = 1.7533471031$.
- **Truth check.** Analytic from the outcome equation, which does not involve `W`. The verifier (i) inverts the Gaussian CDF by erf bisection, (ii) confirms the value is unchanged when the measurement-error variance is altered, which shows the target is defined on the true covariate, (iii) computes the naive target $Q_{0.6}(Y \mid W = 0.5, X_2 = 1)$ under the induced law and confirms it differs materially, documenting the attenuation the case is built to expose, and (iv) checks the median case.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate at the profile, optionally with a 95% interval. Proposed comparators: naive substitution of `W` for `X_1`; complete-case analysis restricted to `V = 1`; and a validation-based correction that uses the surrogate on all rows together with the validation subsample. All receive identical columns including `V`.
- **Scoring and replication.** Attempt 1000 tables at $n = 1000$, shared across methods. Report bias, RMSE, empirical coverage and interval length at the nominal 95% level, plus the average validation subsample size. Count failed or non-converged fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=128, seed=1729)`, and check five equal-length columns, `V` binary, `X1` exactly zero wherever `V = 0`, and `X1` unequal to `W` almost everywhere; then compare `truth.py` and run `verify.py`.
