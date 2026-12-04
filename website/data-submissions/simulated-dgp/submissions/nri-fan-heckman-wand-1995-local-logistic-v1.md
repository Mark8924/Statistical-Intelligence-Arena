# Local logistic regression: a conditional classification probability at one covariate value

## Research question

- **Primary domain.** `nonparametric_regression`
- **Keywords.** Binary outcome; Local likelihood; Classification probability; Odd link function
- **Question and intended use.** Estimate the probability that a binary outcome equals one at a fixed covariate value when the log-odds is a smooth odd function. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a conditional classification probability with a link function that is nonlinear on the probability scale, where a linear-probability or global-logistic fit is biased. The odd structure of the log-odds makes the design symmetric, which the verification exploits; a method that ignores the symmetry is not wrong, but one that mis-specifies the link is.

## Study design and data source

- **Motivation and references.** [Fan, J., Heckman, N. E. and Wand, M. P. (1995). Local polynomial kernel regression for generalized linear models and quasi-likelihood functions. Journal of the American Statistical Association 90(429), 141-150. DOI: 10.1080/01621459.1995.10476496.](https://doi.org/10.1080/01621459.1995.10476496), which develops local polynomial quasi-likelihood estimation for generalized linear models with a smooth mean function. The source supports the local-likelihood mechanism and the binary-outcome problem. The log-odds function, the query point and the sample sizes are declared settings of this collection.
- **Population and sampling.** Independent individuals; i.i.d. rows with a covariate uniform on (-1, 1) and a Bernoulli outcome whose success probability is a logistic transform of a smooth odd function. Proposed smoke-check size n = 200 and benchmark size n = 2000, because binary outcomes carry less information per row. These sizes are editorial choices.

## DAG and identification

- **Variables and causal structure.** `X` is the observed covariate and `Y` the observed binary outcome. The log-odds is odd in the covariate, so the probability at `-x` is one minus the probability at `x`.
- **DAG edges.** `X -> Y`
- **Assumptions.** (i) i.i.d. rows; (ii) the log-odds of the outcome is a smooth function of the covariate; (iii) the covariate density is positive in a neighbourhood of the query value, so the local likelihood is well posed; (iv) the outcome is Bernoulli conditional on the covariate. No causal assumption is involved.

```mermaid
flowchart LR
  X["X (continuous covariate)"]
  Y["Y (binary outcome)"]
  X --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per individual; columns `X` and `Y`. `Y` is binary. The log-odds function and the success probability are not exported.
- **Draw order and scenarios.** Draw `X` uniform on (-1, 1), compute the success probability from the log-odds, then draw the Bernoulli outcome. One scenario is registered.

### Structural equations

- **Structural parents.** `X -> Y`

```math
X \sim \mathrm{Uniform}(-1, 1), \qquad g(x) = 1.2x + 0.6\sin(2\pi x), \qquad g(-x) = -g(x)
```

```math
p(x) = \mathrm{expit}(g(x)) = \frac{1}{1 + e^{-g(x)}}, \qquad Y \mid X \sim \mathrm{Bernoulli}(p(X))
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $X$ | Observed covariate | Uniform(-1,1); exported as `X`. |
| $Y$ | Binary outcome | Bernoulli with success probability $p(X)$; exported as `Y` in {0,1}. |
| $g$ | Log-odds function | $1.2x + 0.6\sin(2\pi x)$, odd on $[-1,1]$. |
| $p$ | Success probability | $\mathrm{expit}(g(x))$; strictly inside $(0,1)$ on the support. |
| $x_0$ | Query point | $0.4$. |
| $n, i$ | Table size and row index | Public check $n = 200$; proposed benchmark $n = 2000$. |

## Data-generating process and estimand

- **Estimand.** Conditional classification probability. $\theta = p(x_0) = \mathrm{expit}(g(0.4)) = \mathrm{expit}(0.832671) = 0.696919$ at $x_0 = 0.4$, on the probability scale.
- **Truth check.** Analytic: $g(0.4) = 0.48 + 0.6\sin(0.8\pi) = 0.832671$ and $\mathrm{expit}(0.832671) = 0.696919$. The verifier solves the log-odds equation $p/(1-p) = e^{g(x_0)}$ by bisection on the probability scale, which is numerically independent of evaluating the logistic function directly, checks the symmetry identity $p(x_0) + p(-x_0) = 1$ that follows from $g$ being odd, and checks that the probability is strictly interior.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate of $p(x_0)$, optionally with a 95% interval. Proposed comparators: global logistic regression with a linear index; local-constant and local-linear logistic fits; and a linear-probability regression, which can leave the unit interval. All use identical columns.
- **Scoring and replication.** Attempt 1000 tables at $n = 2000$, shared across methods. Report bias, RMSE on the probability scale, empirical coverage and interval length at the nominal 95% level, and the frequency of boundary estimates outside [0, 1] for the linear-probability comparator. Count failed fits against total attempts. No performance result is claimed here.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=200, seed=1729)`, and check two equal-length columns, `X` inside [-1, 1] and `Y` binary with an observed success rate between 0.35 and 0.65; then compare `truth.py` and run `verify.py`.
