# Nonparametric regression with a mismeasured covariate: conditional mean of the surrogate

## Research question

- **Primary domain.** `nonparametric_regression`
- **Keywords.** Errors in variables; Deconvolution; Attenuation; Conditional mean at a fixed surrogate value
- **Question and intended use.** Estimate the conditional mean of the outcome given an error-prone covariate at one fixed surrogate value, when the true covariate is never observed. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a conditional mean curve that is attenuated relative to the true regression function. A smoother that ignores measurement error estimates the conditional mean given the surrogate, which is a different and flatter function; the case measures that gap explicitly. It separates deconvolution-type estimators from naive smoothing and from regression on the noisy covariate treated as exact.

## Study design and data source

- **Motivation and references.** [Fan, J. and Truong, Y. K. (1993). Nonparametric regression with errors in variables. The Annals of Statistics 21(4), 1900-1925. DOI: 10.1214/aos/1176349402.](https://doi.org/10.1214/aos/1176349402), which studies kernel deconvolution when the covariate is measured with classical additive error. The source supports the mechanism and the deconvolution problem. The error variance, the coefficient values, the query point and the sample sizes are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows. The true covariate is standard normal, the surrogate adds independent Gaussian error with standard deviation 0.4, and the outcome adds independent Gaussian noise. Proposed smoke-check size n = 200 and benchmark size n = 1000 are editorial choices.

## DAG and identification

- **Variables and causal structure.** `X` is the latent true covariate and is never observed; `W` is the observed surrogate; `Y` is the observed outcome. The target is the conditional mean of `Y` given `W`, which is identified directly from the observed pair, so the case does not require an external validation sample.
- **DAG edges.** `X -> W, X -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) classical additive error: `W = X + U` with `U` normal, independent of `X` and of the outcome disturbance; (iii) `X` is normal, which makes the conditional law of `X` given `W` available in closed form and therefore makes the target analytic; (iv) the target is the conditional mean given the surrogate, not a deconvolved version of the true regression function. Assumption (iii) is substantive: with non-normal `X` the target would still be identified but no longer closed form.

```mermaid
flowchart LR
  X["X (latent true covariate)"]
  W["W (observed surrogate)"]
  Y["Y (outcome)"]
  X --> W
  X --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `W` and `Y`. The true covariate, the measurement error and the regression function are not exported.
- **Draw order and scenarios.** Draw `X`, then the measurement error and the outcome disturbance independently, then `W` and `Y`. One scenario is registered.

### Structural equations

- **Structural parents.** `X -> W, X -> Y`

```math
X \sim \mathrm{Normal}(0,1), \qquad U \sim \mathrm{Normal}(0, 0.16), \quad U \perp X, \qquad W = X + U
```

```math
m(x) = 1.0 + 1.2x + 0.5x^{2}, \qquad \epsilon \sim \mathrm{Normal}(0,1), \quad \epsilon \perp (X, U), \qquad Y = m(X) + \epsilon
```

```math
X \mid W = w \sim \mathrm{Normal}\left(\kappa w, \ \kappa \sigma_U^{2}\right), \qquad \kappa = \frac{1}{1 + \sigma_U^{2}}
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X$ | Latent true covariate | Standard normal; never exported. |
| $U$ | Measurement error | Normal with variance $0.16$; never exported. |
| $W$ | Observed surrogate | $X + U$; exported as `W`. |
| $Y$ | Observed outcome | $m(X) + \epsilon$; exported as `Y`. |
| $m$ | True regression function | $1.0 + 1.2x + 0.5x^2$. |
| $\kappa$ | Attenuation factor | $1/(1 + \sigma_U^2) = 1/1.16 = 0.862069$. |
| $\sigma_U^2$ | Measurement-error variance | $0.16$, so the error standard deviation is $0.4$. |
| $\epsilon$ | Outcome disturbance | Independent standard normal; never exported. |
| $w_0$ | Query point | $0.8$ on the surrogate scale. |
| $n, i$ | Table size and row index | Public check $n = 200$; proposed benchmark $n = 1000$. |

## Data-generating process and estimand

- **Estimand.** Conditional mean given the surrogate. $\theta = E[Y \mid W = w_0] = 1.0 + 1.2\kappa w_0 + 0.5\left((\kappa w_0)^2 + \kappa\sigma_U^2\right)$ at $w_0 = 0.8$, which equals $2.134364$. This is the observed-data functional, not the deconvolved $m(w_0)$.
- **Truth check.** Analytic by integrating $m$ against the closed-form conditional law of $X$ given $W$: with $\kappa = 1/1.16$ and $\kappa\sigma_U^2 = 0.137931$, the value is $1.0 + 1.2(0.689655) + 0.5(0.475624 + 0.137931) = 2.134364$. The verifier recomputes the same conditional expectation by Gauss-Hermite quadrature, checks the zero-error limit $m(w_0) = 2.28$, and reports the attenuation gap of about $0.146$ so that the size of the effect under test is explicit.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate of $E[Y \mid W = w_0]$ and, for deconvolution methods, a separate estimate of $m(w_0)$. Proposed comparators: local-linear regression of `Y` on `W` as the naive benchmark; a kernel deconvolution estimator that uses the known error variance; and a local-quadratic version to isolate bias. The naive smoother consistently estimates the registered target, so the comparison is about efficiency and about the deconvolved curve, not about consistency for this target.
- **Scoring and replication.** Attempt 500 tables at $n = 1000$, shared across methods. Report bias and RMSE for the registered target, and separately for the deconvolved curve where a method produces one, with Monte Carlo uncertainty. Count failed or non-finite fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=200, seed=1729)`, and check two equal-length columns with finite values and a sample variance of `W` above one, consistent with additive error; then compare `truth.py` and run `verify.py`.
