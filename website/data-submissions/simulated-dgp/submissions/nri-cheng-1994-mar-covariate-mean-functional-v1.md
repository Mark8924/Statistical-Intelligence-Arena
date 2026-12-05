# Mean functional under a covariate missing at random, with a finite placeholder column

## Research question

- **Primary domain.** `nonparametric_regression`
- **Keywords.** Missing at random; Mean functional; Placeholder masking; Nonparametric regression
- **Question and intended use.** Estimate the population mean outcome, expressed as the expectation of a nonparametric regression function, when one covariate is missing at random for a substantial share of rows. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a mean functional that is identified under missingness at random, using an observation indicator, while complete-case analysis discards about 40 percent of rows. The case separates estimators that use the indicator from ones that treat the placeholder value as data, which biases the mean.

## Study design and data source

- **Motivation and references.** [Cheng, P. E. (1994). Nonparametric estimation of mean functionals with data missing at random. Journal of the American Statistical Association 89(425), 81-87. DOI: 10.1080/01621459.1994.10476448.](https://doi.org/10.1080/01621459.1994.10476448), which estimates mean functionals by nonparametric regression when covariates are missing at random. The source supports the missing-at-random mechanism and the mean-functional target. The coefficients, missingness coefficients, missing rate and sample sizes are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows. Two covariates, one continuous and one binary, and a Gaussian outcome. The observation indicator depends only on the fully observed binary covariate, so the missingness is at random and ignorable for the mean functional.

## DAG and identification

- **Variables and causal structure.** `X1` is the continuous covariate: it is observed when `R = 1` and replaced by the finite placeholder `0.0` when `R = 0`. `X2` is a binary covariate observed on every row. `Y` is the outcome, always observed. `R` is the observation indicator. Missingness depends on `X2` only, which is what makes it missing at random rather than missing not at random.
- **DAG edges.** `X1 -> Y, X2 -> Y, X2 -> R`
- **Assumptions.** (i) i.i.d. rows; (ii) missingness at random: `R` is independent of `(X1, Y)` given `X2`, the fully observed covariate; (iii) the observation probability is bounded away from zero, so no stratum is entirely missing; (iv) the mean functional is finite. Under (ii) and (iii) the marginal mean is identified without imputation; the placeholder is an interface convention, not a model.

```mermaid
flowchart LR
  X1["X1 (continuous covariate)"]
  X2["X2 (binary covariate)"]
  R["R (observation indicator)"]
  Y["Y (outcome)"]
  X1 --> Y
  X2 --> Y
  X2 --> R
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X1`, `X2`, `R`, `Y`. `X1` equals the observed value when `R = 1` and the placeholder `0.0` when `R = 0`; methods must mask it with `R`.
- **Draw order and scenarios.** Draw `X1` and `X2`, then `Y`, then the observation indicator from a logistic function of `X2` only, then mask `X1`. One scenario is registered.

### Structural equations

- **Structural parents.** `X1 -> Y, X2 -> Y, X2 -> R`

```math
X_1 \sim \mathrm{Uniform}(0,1), \quad X_2 \sim \mathrm{Bernoulli}(0.5), \quad X_1 \perp X_2
```

```math
m(X) = 1.0 + 2.0X_1 - 0.5X_2, \qquad \epsilon \sim \mathrm{Normal}(0,1), \qquad Y = m(X) + \epsilon
```

```math
P(R = 1 \mid X_1, X_2) = \mathrm{expit}(1.0 + 0.8X_2), \qquad X_1^{\mathrm{obs}} = R\,X_1
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X_1$ | Continuous covariate | Uniform(0,1); observed only when $R = 1$. |
| $X_2$ | Binary covariate | Bernoulli(0.5); always observed; also drives missingness. |
| $R$ | Observation indicator | Bernoulli with success probability $\mathrm{expit}(1.0 + 0.8X_2)$, which is $0.731$ when $X_2 = 0$ and $0.858$ when $X_2 = 1$. |
| $Y$ | Outcome | $m(X) + \epsilon$; always observed. |
| $m$ | Regression function | $1.0 + 2.0X_1 - 0.5X_2$. |
| $\epsilon$ | Disturbance | Independent standard normal; never exported. |
| $\theta$ | Mean functional | $E[m(X)] = 1.0 + 2.0(0.5) - 0.5(0.5) = 1.75$. |
| $n, i$ | Table size and row index | Public check $n = 200$; proposed benchmark $n = 1000$. |

## Data-generating process and estimand

- **Estimand.** Mean functional. $\theta = E[Y] = E[m(X_1, X_2)] = 1.0 + 2.0\,E[X_1] - 0.5\,E[X_2] = 1.75$, on the outcome scale, for the full population rather than the observed subsample.
- **Truth check.** Analytic from the marginal moments: $E[X_1] = 1/2$ and $E[X_2] = 1/2$, so $\theta = 1.75$. The verifier recomputes the same expectation by numerical integration over a fine grid in $X_1$ and the exact Bernoulli average in $X_2$, checks that the value is invariant to the missingness coefficients, which is the practical content of missingness at random, and checks the value against a large-sample Monte Carlo with a 0.02 tolerance.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate of the population mean. Proposed comparators: complete-case analysis restricted to `R = 1`, expected to be biased because missingness depends on `X_2`; inverse-probability weighting using an estimated observation model; and a regression-imputation estimator that fits `m` on observed rows and averages over all rows. All receive identical columns including `R`.
- **Scoring and replication.** Attempt 1000 tables at $n = 1000$, shared across methods. Report bias, RMSE, empirical coverage and interval length at the nominal 95% level, and the realised observed fraction. Count failed fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=200, seed=1729)`, and check four equal-length columns, `R` binary, `X1` exactly zero wherever `R = 0`, and an observed fraction near 0.79; then compare `truth.py` and run `verify.py`.
