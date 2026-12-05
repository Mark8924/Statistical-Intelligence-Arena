# Composite quantile regression under parallel conditional quantile functions

## Research question

- **Primary domain.** `quantile`
- **Keywords.** Composite quantile regression; Parallel quantile functions; Asymmetric Laplace disturbance; Location shift
- **Question and intended use.** Estimate the conditional 0.9-quantile at one profile when four independent covariates enter linearly, three carry signal, and the disturbance is a right-skewed two-piece exponential that is independent of the covariates. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover an upper conditional quantile when the disturbance is independent of the covariates, so the conditional quantile functions at every level are parallel and differ only by a vertical shift. A method that fits one extreme level in isolation uses few effective observations per tail and is noisy, while pooling several check losses recovers the same vertical gap with lower variance; a least-squares plug-in with a symmetric correction is biased because the law is right skewed. The design also shows whether an implementation exploits the parallel structure or silently lets slopes vary by level.

## Study design and data source

- **Motivation and references.** [Zou, H. and Yuan, M. (2008). Composite quantile regression and the oracle model selection theory. The Annals of Statistics 36(3), 1108-1126. DOI: 10.1214/07-AOS507.](https://doi.org/10.1214/07-AOS507), which studies a linear location-shift model and estimates the common coefficient vector by pooling check losses at several quantile levels. The source supports the parallel-quantile structure and the composite objective. The covariate grid, the two-piece asymmetric Laplace law, the level and the profile are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows with four independent standard-normal covariates and a two-piece asymmetric Laplace disturbance carrying 0.3 probability mass below zero, with left scale 0.6 and right scale 1.4. Proposed smoke-check size n = 128 and benchmark size n = 500 are editorial choices.

## DAG and identification

- **Variables and causal structure.** `X1` to `X4` are observed covariates, mutually independent and standard normal; the slope on `X4` is exactly zero, so `X4` is drawn as an isolated node with no arrow into `Y`. `Y` is the observed outcome. The disturbance is the only latent term and does not interact with the covariates, which is what makes the conditional quantile functions parallel.
- **DAG edges.** `X1 -> Y, X2 -> Y, X3 -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) a linear conditional quantile function whose slopes do not vary with the level; (iii) a disturbance independent of the covariates with a strictly increasing CDF, so every conditional quantile is unique; (iv) a finite second moment, so least squares remains a meaningful comparator. No causal assumption applies.

```mermaid
flowchart LR
  X1["X1 (observed covariate)"]
  X2["X2 (observed covariate)"]
  X3["X3 (observed covariate)"]
  X4["X4 (observed, zero slope)"]
  Y["Y (outcome)"]
  X1 --> Y
  X2 --> Y
  X3 --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X1` to `X4` and `Y`. The coefficients, the disturbance law and the quantile are not exported.
- **Draw order and scenarios.** Draw four independent standard-normal covariates, then a two-piece asymmetric Laplace disturbance by inverse transform, then form `Y`. One scenario is registered.

### Structural equations

- **Structural parents.** `X1 -> Y, X2 -> Y, X3 -> Y`

```math
X_j \overset{\mathrm{iid}}{\sim} \mathrm{Normal}(0,1), \quad j = 1, 2, 3, 4
```

```math
\varepsilon \sim \mathrm{TwoPieceLaplace}(p = 0.3,\ \sigma_- = 0.6,\ \sigma_+ = 1.4), \qquad \varepsilon \perp X
```

```math
Y = 1.0 + 1.0\,X_1 - 0.8\,X_2 + 0.6\,X_3 + 0.0\,X_4 + \varepsilon
```

```math
Q_\tau(Y \mid X = x) = 1.0 + 1.0\,x_1 - 0.8\,x_2 + 0.6\,x_3 + Q_\tau(\varepsilon), \qquad 0 < \tau < 1
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X_j, j$ | Observed covariates | Independent standard normal; $j = 1, \ldots, 4$. |
| $Y$ | Observed outcome | $1.0 + 1.0X_1 - 0.8X_2 + 0.6X_3 + \varepsilon$; the slope on $X_4$ is zero. |
| $\varepsilon$ | Two-piece asymmetric Laplace disturbance | $P(\varepsilon < 0) = p = 0.3$ with left scale $\sigma_- = 0.6$ and right scale $\sigma_+ = 1.4$; never exported. |
| $p$ | Mass below zero | $0.3$; declared calibration. |
| $\sigma_-, \sigma_+$ | Left and right scales | $0.6$ and $1.4$; declared calibration. |
| $m(X)$ | Conditional location | $1.0 + 1.0X_1 - 0.8X_2 + 0.6X_3$; $X_4$ does not enter. |
| $x_0$ | Query point | $(0.5, -0.5, 1.0, 0)$. |
| $\tau$ | Quantile level | $0.9$. |
| $n, i$ | Table size and row index | Public check $n = 128$; proposed benchmark $n = 500$. |

## Data-generating process and estimand

- **Estimand.** Conditional quantile and the parallel-quantile property it implies. $\theta = Q_{0.9}(Y \mid X = x_0) = 2.5 + 1.4 \times \log 7 = 2.5 + 2.7242742087 = 5.2242742087$, where $Q_{0.9}(\varepsilon) = -\sigma_+ \log\left((1 - 0.9)/(1 - p)\right) = 1.4\log 7$ for the registered two-piece law. Because the disturbance is independent of the covariates, adding the same expression at another profile returns that profile's conditional quantile, so the gap between any two profiles is the same at every level.
- **Truth check.** Analytic: the location is $1.0 + 0.5 + 0.4 + 0.6 = 2.5$ and the two-piece asymmetric Laplace 0.9-quantile is $1.4\log 7 = 2.7242742087$, so the target is 5.2242742087. The verifier inverts the two-piece CDF by bisection, checks that the gap between two profiles is identical at levels 0.25, 0.5, 0.75, 0.9 and 0.95, checks that moving the zero-slope coordinate does not move the target, contrasts the median offset with the mean offset to exhibit the skew, and checks monotonicity.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate and an interval at $x_0$. Proposed comparators: composite quantile regression pooling levels 0.1 to 0.9; single-level quantile regression at 0.9, which draws only on the upper tail of the sample; and a least-squares plug-in with a normal quantile correction, expected to be biased because the disturbance is right skewed. All receive identical columns.
- **Scoring and replication.** Attempt 1000 tables at $n = 500$, shared across methods. Report bias, RMSE, empirical coverage and interval length at the nominal 95% level, and record how many quantile levels each method pooled. Count failed optimisations against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=128, seed=1729)`, and check five equal-length columns and a positive sample skewness of the outcome; then compare `truth.py` and run `verify.py`.
