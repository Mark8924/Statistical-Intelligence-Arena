# Spatially inhomogeneous regression: a piecewise-smooth signal with two jumps observed with noise

## Research question

- **Primary domain.** `nonparametric_regression`
- **Keywords.** Discontinuity; Spatially inhomogeneous smoothness; Fixed design; Wavelet benchmark signal
- **Question and intended use.** Estimate the noise-free signal at one interior point when the signal is continuous but has two jump discontinuities and is observed at an equispaced design with additive Gaussian noise. Candidate for evaluation; scientific acceptance pending.
- **Behavior under test.** Recover a function value near jumps, where a kernel smoother with a fixed bandwidth must trade bias against variance globally, while an adaptive method can localise. The case separates adaptive from non-adaptive smoothers at a point close enough to a jump that the choice matters, yet far enough that the target is well defined and not a one-sided limit.

## Study design and data source

- **Motivation and references.** [Donoho, D. L. and Johnstone, I. M. (1995). Adapting to unknown smoothness via wavelet shrinkage. Journal of the American Statistical Association 90(432), 1200-1224. DOI: 10.1080/01621459.1995.10476626.](https://doi.org/10.1080/01621459.1995.10476626), which introduces the HeaviSine signal as a benchmark for spatially inhomogeneous smoothness in nonparametric regression. The source supports the mechanism and the benchmark role of the signal. The noise level, the query point and the sample sizes are declared settings of this collection.
- **Population and sampling.** Independent observations on a fixed equispaced design: `t_i = (i - 1/2)/n` for `i = 1, ..., n`, with independent Gaussian noise of standard deviation 0.1. Proposed smoke-check size n = 128 and benchmark size n = 1024 are editorial choices; the source's own grid sizes are not reproduced.

## DAG and identification

- **Variables and causal structure.** `T` is the fixed design point and `Y` the noisy observation. The signal has two jumps, at 0.3 and 0.72, and is smooth elsewhere. The design is not random, so there is no covariate density to estimate.
- **DAG edges.** `T -> Y`
- **Assumptions.** (i) independent observations conditional on the design; (ii) additive Gaussian noise with known standard deviation; (iii) the signal is evaluated pointwise, so the target is a scalar rather than an integrated risk; (iv) the query point does not coincide with a jump, so the value is unambiguous. Pointwise accuracy is not the same as uniform risk over the interval, and no simultaneous-band claim is made.

```mermaid
flowchart LR
  T["T (fixed design point)"]
  Y["Y (noisy observation)"]
  T --> Y
```

## Variables and data-generating process

- **Variables and observed input.** One row per design point; columns `T` and `Y`. The signal, the jump locations and the noise realisations are not exported as separate columns.
- **Draw order and scenarios.** Place the design points deterministically, evaluate the signal, then add independent Gaussian noise with standard deviation 0.1. One scenario is registered.

### Structural equations

- **Structural parents.** `T -> Y`

```math
t_i = \frac{i - 1/2}{n}, \quad i = 1, \ldots, n
```

```math
m(t) = 4\sin(4\pi t) - \mathrm{sgn}(t - 0.3) - \mathrm{sgn}(0.72 - t), \qquad \mathrm{sgn}(0) = 1
```

```math
\epsilon_i \overset{\mathrm{iid}}{\sim} \mathrm{Normal}(0, 0.01), \qquad Y_i = m(t_i) + \epsilon_i
```

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $t_i, n$ | Fixed design points and table size | $t_i = (i - 1/2)/n$; public check $n = 128$; proposed benchmark $n = 1024$. |
| $m$ | Benchmark signal | $4\sin(4\pi t) - \mathrm{sgn}(t - 0.3) - \mathrm{sgn}(0.72 - t)$, with $\mathrm{sgn}(0) = 1$. |
| $\mathrm{sgn}$ | Sign function convention | $\mathrm{sgn}(u) = 1$ for $u \ge 0$ and $-1$ otherwise, so the signal is right-continuous at $t = 0.3$ and left-continuous at $t = 0.72$, where the second sign term takes its value from the left. |
| $\epsilon_i$ | Noise | Independent normal with variance $0.01$, that is standard deviation $0.1$; never exported. |
| $Y_i$ | Observed outcome | $m(t_i) + \epsilon_i$; exported as `Y`. |
| $t_0$ | Query point | $0.4$, which lies between the two jumps and away from both. |

## Data-generating process and estimand

- **Estimand.** Signal value. $\theta = m(0.4) = 4\sin(1.6\pi) - 1 - 1 = -3.804226 - 2 = -5.804226$, a deterministic quantity because the target is the noise-free signal.
- **Truth check.** Analytic evaluation of the closed-form signal at $t_0 = 0.4$, where both sign terms equal $+1$. The verifier checks three further exact values that pin down the convention: $m(0.1) = 4\sin(0.4\pi) = 3.804226$, $m(0.75) = 4\sin(3\pi) + 1 - 1 = 0$, and the one-sided limits at the second jump, which differ by two. It also checks that the target does not depend on the noise level.

## Benchmark comparison

- **Output and comparator.** Expected output: a scalar estimate of $m(0.4)$, optionally with a 95% interval. Proposed comparators: local-linear smoothing with a global bandwidth; total-variation or fused-lasso denoising; wavelet shrinkage with a universal threshold; and a run-median filter. All receive identical design points and responses.
- **Scoring and replication.** Attempt 1000 tables at $n = 1024$, shared across methods. Report pointwise bias, RMSE, empirical coverage and interval length at the nominal 95% level, and additionally the integrated squared error over the grid as a secondary summary. Count failed fits against total attempts. No performance result is claimed here, and no uniform-risk claim is made from a pointwise target.

## Materials and access

- **Public materials.** The proposal, generator, analytic truth and independent verification are released with this case file. The article is cited by DOI and is not redistributed.
- **Reproduction and protected materials.** Read `config.json` scenario `original`, call `generator.generate(config, n=128, seed=1729)`, and check two equal-length columns, design points strictly inside (0, 1) and increasing by 1/n, and finite responses; then compare `truth.py` and run `verify.py`.
