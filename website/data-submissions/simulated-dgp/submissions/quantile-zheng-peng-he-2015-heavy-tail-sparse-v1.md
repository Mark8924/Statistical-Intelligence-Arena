# Sparse quantile regression with heavy-tailed disturbances at an upper level

## Research question

- **Primary domain.** `quantile`
- **Keywords.** Sparse quantile regression; Heavy-tailed disturbances; Student t errors; Upper-tail conditional quantile
- **Question and intended use.** Estimate the conditional 0.75-quantile at one fixed profile when fifteen covariates are observed, three carry signal, and the disturbance has a Student t law with three degrees of freedom. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover an upper conditional quantile when residuals are heavy-tailed and the design is sparse. Methods tuned for Gaussian errors, or that use residual variance as a scale proxy, behave differently: a t3 disturbance has no fourth moment and its 0.75-quantile differs materially from the Gaussian one. The case therefore stresses the interaction between sparsity and tail behaviour.

## Study design and data source

- **Motivation and references.** [Zheng, Q., Peng, L. and He, X. (2015). Globally adaptive quantile regression with ultra-high dimensional data. The Annals of Statistics 43(5), 2225-2258. DOI: 10.1214/15-AOS1340.](https://doi.org/10.1214/15-AOS1340), whose Section 4 simulations use a sparse linear quantile model with $n = 200$, $p = 400$, AR(1) multivariate-normal covariates with correlation $0.5^{{|j-k|}}$, standard-normal disturbances, three or six nonzero coefficients and $\tau \in \{0.25, 0.50, 0.75\}$. The source supports the sparse linear quantile mechanism in high dimension. It contains no Student-$t$ or heavy-tailed error law: the $t_3$ disturbance registered here is introduced to add a heavy-tail stress case and is declared as an adaptation, not a reproduction. The dimension, coefficient grid, degrees of freedom, level and query point are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows with fifteen independent standard-normal covariates. Proposed smoke-check size n = 128 and benchmark size n = 400 are editorial choices; fifteen covariates against n = 400 is a moderate, not ultra-high, dimension and this is stated explicitly.

## DAG and identification

- **Variables and causal structure.** `X1` to `X15` are observed covariates; only `X1`, `X4` and `X9` have nonzero slopes. `Y` is the observed outcome. No latent variable other than the disturbance, which is not exported.
- **DAG edges.** `X1 -> Y, X2 -> Y, X3 -> Y, X4 -> Y, X5 -> Y, X6 -> Y, X7 -> Y, X8 -> Y, X9 -> Y, X10 -> Y, X11 -> Y, X12 -> Y, X13 -> Y, X14 -> Y, X15 -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) a sparse linear conditional quantile at the registered level; (iii) a continuous t3 disturbance with unit scale, so the conditional quantile exists and is unique even though the variance is finite only because of the scale convention; (iv) independent covariates, so no collinearity. No causal assumption applies.

```mermaid
flowchart LR
  X1["X1 (observed covariate)"]
  X2["X2 (observed covariate)"]
  X3["X3 (observed covariate)"]
  X4["X4 (observed covariate)"]
  X5["X5 (observed covariate)"]
  X6["X6 (observed covariate)"]
  X7["X7 (observed covariate)"]
  X8["X8 (observed covariate)"]
  X9["X9 (observed covariate)"]
  X10["X10 (observed covariate)"]
  X11["X11 (observed covariate)"]
  X12["X12 (observed covariate)"]
  X13["X13 (observed covariate)"]
  X14["X14 (observed covariate)"]
  X15["X15 (observed covariate)"]
  Y["Y (outcome)"]
  X1 --> Y
  X2 --> Y
  X3 --> Y
  X4 --> Y
  X5 --> Y
  X6 --> Y
  X7 --> Y
  X8 --> Y
  X9 --> Y
  X10 --> Y
  X11 --> Y
  X12 --> Y
  X13 --> Y
  X14 --> Y
  X15 --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X1` to `X15` and `Y`. The active set, the disturbance and the quantile are not exported.
- **Draw order and scenarios.** Draw fifteen independent standard-normal covariates, then three independent squared standard normals for the chi-square(3) denominator, then the standard normal numerator, forming the t3 disturbance, then `Y`. One scenario is registered.

### Structural equations

- **Structural parents.** `X1 -> Y, X2 -> Y, X3 -> Y, X4 -> Y, X5 -> Y, X6 -> Y, X7 -> Y, X8 -> Y, X9 -> Y, X10 -> Y, X11 -> Y, X12 -> Y, X13 -> Y, X14 -> Y, X15 -> Y`

```math
X_j \overset{\mathrm{iid}}{\sim} \mathrm{Normal}(0,1), \quad j = 1, \ldots, 15
```

```math
m(X) = 0.5 + 1.2X_1 - 0.9X_4 + 0.7X_9, \qquad \beta_j = 0 \ \text{for} \ j \notin \{1, 4, 9\}
```

```math
\epsilon = Z_0 \Big/ \sqrt{\tfrac{1}{3}\sum_{k=1}^{3} Z_k^{2}}, \quad Z_k \overset{\mathrm{iid}}{\sim} \mathrm{Normal}(0,1), \qquad Y = m(X) + 1.0\,\epsilon
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X_j, j$ | Observed covariates | Independent standard normal; $j = 1, \ldots, 15$. |
| $Y$ | Observed outcome | $m(X) + \epsilon$. |
| $m(X)$ | Conditional location | $0.5 + 1.2X_1 - 0.9X_4 + 0.7X_9$; all other slopes zero. |
| $\epsilon$ | Standardised t3 disturbance | Student t with three degrees of freedom; heavy tailed, symmetric; never exported. |
| $Z_0, Z_1, Z_2, Z_3$ | Normal building blocks | Independent standard normal; the denominator uses $Z_1, Z_2, Z_3$. |
| $F_\epsilon$ | t3 distribution function | $F_\epsilon(t) = 1/2 + \pi^{-1}\left[ \frac{t/\sqrt{3}}{1 + t^2/3} + \arctan\left(\frac{t}{\sqrt{3}}\right) \right]$. |
| $x_0$ | Query point | $(0.8, 0, \ldots, 0, 0.5 \text{ at } X_4, -0.6 \text{ at } X_9)$: coordinates 1, 4 and 9 equal 0.8, 0.5 and -0.6, the rest zero. |
| $\tau$ | Quantile level | $0.75$. |
| $n, i$ | Table size and row index | Public check $n = 128$; proposed benchmark $n = 400$. |

## Data-generating process and estimand

- **Estimand.** Conditional quantile. $\theta = Q_{0.75}(Y \mid X = x_0) = m(x_0) + F_\epsilon^{-1}(0.75)$, where $F_\epsilon^{-1}(0.75) \approx 0.7649$ for a t3 law and $m(x_0) = 0.59$, so $\theta \approx 1.3548923284$.
- **Truth check.** Analytic location $m(x_0) = 0.5 + 0.96 - 0.45 - 0.42 = 0.59$ plus the t3 quantile obtained by inverting the closed-form t3 CDF to 1e-12 by bisection. The verifier cross-checks the quantile by a 400000-draw Monte Carlo of the empirical t3 quantile with a 2e-2 tolerance, checks the CDF normalisation, checks symmetry, and checks that the t3 value differs from the Gaussian value at the same level.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate at $x_0$, optionally with a 95% interval. Proposed comparators: l1-penalized quantile regression at $\tau = 0.75$; the same fit with a Gaussian plug-in scale; and a trimmed or Huberised quantile fit intended to resist heavy tails. All receive identical columns.
- **Scoring and replication.** Attempt 500 tables at $n = 400$, shared across methods. Report bias, RMSE, support-recovery frequency and the failure rate, with Monte Carlo uncertainty. Count non-converged or non-finite estimates as failures out of total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=128, seed=1729)`, and check sixteen equal-length columns with finite values and sample kurtosis above that of a Gaussian, consistent with a t3 disturbance; then compare `truth.py` and run `verify.py`.
