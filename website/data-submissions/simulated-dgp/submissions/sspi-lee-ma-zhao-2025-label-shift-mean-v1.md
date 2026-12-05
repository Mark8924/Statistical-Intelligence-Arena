# Target outcome mean under continuous Gaussian label shift

## Research question

- **Primary domain.** `semi_supervised`
- **Keywords.** Label shift; Continuous outcome; Anticausal Gaussian; Semiparametric inference; Doubly flexible estimation
- **Question and intended use.** Estimate the target-population continuous outcome mean $`\theta = \mathbb{E}_q[Y] = \mathbb{E}[Y \mid R = 0] = 1`$ and construct a nominal 95% confidence interval from a stacked sample combining labeled source observations $`(X_i, Y_i, R_i = 1)`$ with unlabeled target covariates $`(X_i, R_i = 0)`$ under continuous-outcome label shift. This case is proposed as an evaluation benchmark candidate for semi-supervised and unsupervised domain-adaptation inference under label shift.
- **Behavior under test.** Because the marginal outcome law shifts from $`\mathcal{N}(0, 1)`$ in the labeled source ($`R = 1`$) to $`\mathcal{N}(1, 1)`$ in the unlabeled target ($`R = 0`$) while the anticausal conditional law $`X \mid Y \sim \mathcal{N}_3(\gamma Y, I_3)`$ stays invariant, a labeled-only sample mean converges to $0$ (bias $`-1`$), a naive covariate-shift outcome-regression plug-in $`\mathbb{E}_q[\mathbb{E}_p[Y \mid X]]`$ converges to $0.6$ (bias $`-0.4`$), and a shift-dependent density-ratio plug-in with misspecified $`\rho^*(y)`$ exhibits severe bias and distorted coverage. The design directly tests whether semiparametric label-shift estimators recover $\theta = 1$ with nominal 95% coverage despite working-model misspecification.

## Study design and data source

- **Motivation and references.** Lee, Ma and Zhao (2025), [Doubly Flexible Estimation under Label Shift](https://doi.org/10.1080/01621459.2024.2321653), *Journal of the American Statistical Association* 120(549), 278–290, verified verbatim from the published author manuscript on PubMed Central ([PMC12169888](https://pmc.ncbi.nlm.nih.gov/articles/PMC12169888/), Section 6.1, Continuous Outcome, Figure 1 and Table 1(a) at $n = 1000$) and cross-checked against the author preprint ([arXiv:2307.04250](https://arxiv.org/abs/2307.04250), Section 5, Figure 1 and Table 1). The cohort indicator law $`R_i \sim \mathrm{Bernoulli}(0.5)`$, shifted Gaussian outcomes $`\mathcal{N}(0, 1)`$ versus $`\mathcal{N}(1, 1)`$, invariant 3-dimensional Gaussian covariate law with loading vector $`\gamma = (-0.5, 0.5, 1)^{\top}`$, and sample size $n = 1000$ follow the source verbatim. Adaptations select the larger primary source total sample size $n = 1000$ (the paper reports $n = 500$ and $n = 1000$) and the target mean estimand $`\mathbb{E}_q[Y] = 1`$, encode unavailable target outcomes with finite placeholder `0.0` in `Y_obs` paired with `R`, and preserve the same i.i.d. `Bernoulli(0.5)` labeling law at any other requested $n$.
- **Population and sampling.** Each table draws $n = 1000$ independent and identically distributed rows from the stacked source-and-target population, where $`R_i \sim \mathrm{Bernoulli}(0.5)`$ assigns each unit to the labeled source ($`R_i = 1`$, expected 500 rows) or the unlabeled target ($`R_i = 0`$, expected 500 rows).

## DAG and identification

- **Variables and causal structure.** $R$ (`R`) indicates cohort membership (labeled source $`R = 1`$ versus unlabeled target $`R = 0`$), $Y$ is the complete continuous outcome whose marginal distribution depends on $R$ (latent when $`R = 0`$), $X$ (`X1`, `X2`, `X3`) is the 3-dimensional observed covariate vector generated anticausally from $Y$ alone, and $`Y_{\mathrm{obs}}`$ (`Y_obs`) is the masked outcome. The absence of a direct arrow $`R \to X`$ encodes the label-shift invariance $`X \perp R \mid Y`$.
- **DAG edges.** `R -> Y, Y -> X, Y -> Y_obs, R -> Y_obs`
- **Assumptions.** Units are i.i.d. from the stacked population with positive cohort probability $`\Pr(R = 1) = 0.5 \in (0, 1)`$; label shift holds identically across cohorts ($`p_{X \mid Y}(x, y) = q_{X \mid Y}(x, y) \equiv g(x, y)`$, i.e. $`X \perp R \mid Y`$); and the source conditional density $`p_{Y \mid X}(y, x)`$ satisfies completeness (Lemma 1 of Lee, Ma and Zhao 2025). Here $`Y \mid (X = x, R = 1) \sim \mathcal{N}(-0.2 x_1 + 0.2 x_2 + 0.4 x_3,\, 0.4)`$ is a full-rank Gaussian exponential family with nonzero slope vector $`(-0.2, 0.2, 0.4)^{\top}`$, so completeness holds and $`g(x, y)`$, $`p_Y(y)`$, the true density ratio $`\rho(y) = q_Y(y)/p_Y(y) = \exp(-0.5 + y)`$, $`q_Y(y)`$, and $`\theta = \mathbb{E}_q[Y] = 1`$ are nonparametrically point-identified from the observed law of $`(X, R, Y_{\mathrm{obs}})`$.

```mermaid
flowchart LR
    R["R (label indicator)"] --> Y["Y (complete outcome)"]
    Y["Y (complete outcome)"] --> X["X (observed covariates)"]
    Y["Y (complete outcome)"] --> Y_obs["Y_obs (masked outcome)"]
    R["R (label indicator)"] --> Y_obs["Y_obs (masked outcome)"]
```

## Variables and data-generating process

- **Variables and observed input.** Each row is one observation. Every estimator receives the 5 observed columns `X1`, `X2`, `X3`, `R`, and `Y_obs`. Labeled source rows have `R == 1` and `Y_obs == Y`; unlabeled target rows have `R == 0` and finite placeholder `Y_obs == 0.0`. True target outcomes $`Y_i`$ ($`R_i = 0`$) are excluded from estimator inputs.
- **Draw order and scenarios.** Under the single scenario `original` ($n = 1000$): draw $`R_i \overset{\mathrm{iid}}{\sim} \mathrm{Bernoulli}(0.5)`$; draw $`Y_i \mid (R_i = 1) \sim \mathcal{N}(0, 1)`$ and $`Y_i \mid (R_i = 0) \sim \mathcal{N}(1, 1)`$; draw $`X_i \mid (Y_i, R_i) \sim \mathcal{N}_3(\gamma Y_i, I_3)`$ with $`\gamma = (-0.5, 0.5, 1)^{\top}`$; mask target outcomes as $`Y_{\mathrm{obs}, i} = R_i Y_i`$.

### Structural equations

- **Structural parents.** `R -> Y, Y -> X, Y -> Y_obs, R -> Y_obs`

```math
\begin{aligned}
R_i &\overset{\mathrm{iid}}{\sim} \mathrm{Bernoulli}(0.5), \qquad i = 1, \ldots, n, \qquad n = 1000, \\
Y_i \mid (R_i = 1) &\sim \mathcal{N}(0, 1), \qquad Y_i \mid (R_i = 0) \sim \mathcal{N}(1, 1), \\
X_i \mid (Y_i, R_i) &\sim \mathcal{N}_3(\gamma Y_i, I_3), \qquad \gamma = (-0.5, 0.5, 1)^{\top}, \\
Y_{\mathrm{obs}, i} &= R_i Y_i.
\end{aligned}
```

The stacked sample has total size $n = 1000$ with stochastic cohort sizes $`n_1 = \sum_{i=1}^n R_i \sim \mathrm{Binomial}(1000, 0.5)`$ labeled source rows and $`n_0 = n - n_1`$ unlabeled target rows. Unlabeled target rows carry finite placeholder $`Y_{\mathrm{obs}, i} = 0`$.

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| $`i, n`$ | Row index and stacked sample size | $i = 1, \ldots, n$; primary source total size $n = 1000$ (stochastic cohort sizes $`n_1 = \sum_{i=1}^n R_i`$ and $`n_0 = n - n_1`$). |
| $`R_i`$ | Source cohort and label indicator | Independent $`\mathrm{Bernoulli}(0.5)`$ draw; equals $1$ for labeled source ($\mathcal{P}$) and $0$ for unlabeled target ($\mathcal{Q}$); column `R`. |
| $`Y_i`$ | Complete continuous outcome | Drawn from $`\mathcal{N}(0, 1)`$ when $`R_i = 1`$ and $`\mathcal{N}(1, 1)`$ when $`R_i = 0`$; unobserved when $`R_i = 0`$. |
| $`X_i`$ | Observed 3-dimensional covariates | Drawn from invariant conditional law $`\mathcal{N}_3(\gamma Y_i, I_3)`$ given $`Y_i`$; columns `X1`, `X2`, `X3`. |
| $`\gamma`$ | Covariate loading vector | Fixed vector $`(-0.5, 0.5, 1)^{\top}`$ with squared norm $`\lVert \gamma \rVert_2^2 = 1.5`$. |
| $`I_3`$ | Covariate noise covariance | $`3 \times 3`$ identity matrix; conditional covariate noise given $`Y_i`$ has independent standard normal components. |
| $`Y_{\mathrm{obs}, i}`$ | Observed masked outcome | Equals $`Y_i`$ when $`R_i = 1`$ and finite placeholder `0.0` when $`R_i = 0`$; column `Y_obs`. |
| $`\theta`$ | Target outcome mean estimand | $`\theta = \mathbb{E}_q[Y] = \mathbb{E}[Y \mid R = 0] = 1`$. |

## Data-generating process and estimand

- **Estimand.** Target-population continuous outcome mean. $`\theta = \mathbb{E}_q[Y] = \mathbb{E}[Y \mid R = 0] = 1`$.
- **Truth check.** The target Gaussian mean equals $1$ analytically. Independent verification in `verify.py` confirms the conjugate source posterior $`Y \mid (X = x, R = 1) \sim \mathcal{N}(-0.2 x_1 + 0.2 x_2 + 0.4 x_3,\, 0.4)`$, verifies that the naive covariate-shift regression plug-in converges to $0.6 \neq 1$, recovers $\theta = 1$ via exact covariate-moment inversion from observed source-target moments and via 128-point Gauss-Hermite quadrature of the true density ratio $`\rho(y) = \exp(-0.5 + y)`$, and validates large-sample generated source and target moments, labeled OLS fits, and observed-data moment inversion.

## Benchmark comparison

- **Output and comparator.** Methods return a scalar point estimate of $`\theta = \mathbb{E}_q[Y]`$ and a nominal 95% confidence interval using `X1`, `X2`, `X3`, `R`, and `Y_obs`. Comparators include the doubly flexible and singly flexible semiparametric label-shift estimators of Lee, Ma and Zhao (2025) (with misspecified working nuisance models $`\rho^*`$ and $`p_{Y \mid X}^{\star}`$), a shift-dependent density-ratio plug-in baseline, a naive covariate-shift outcome-regression plug-in, and a labeled-only sample mean.
- **Scoring and replication.** Evaluate all methods on 1,000 paired independent replicate tables at $n = 1000$. Report bias, RMSE, empirical 95% coverage, mean interval width, Monte Carlo standard errors, valid denominators, and all failure or nonconvergence counts.

## Materials and access

- **Public materials.** The simulation design is documented in Lee, Ma and Zhao (2025), [DOI](https://doi.org/10.1080/01621459.2024.2321653), [PubMed Central author manuscript (PMC12169888)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12169888/), and [arXiv:2307.04250](https://arxiv.org/abs/2307.04250), governed by publisher terms.
- **Reproduction and protected materials.** The private review archive `sspi-lee-ma-zhao-2025-label-shift-mean-v1.zip` (SHA-256 `9c84b74ae52e089c9ca5496915197bdeb17919f59793a45f04ea4c205074a160`) bundles `generator.py`, `truth.py`, `verify.py`, `reproduce.py`, `collection.json`, `config.json`, `schema.csv`, `card.md`, `PROVENANCE.md`, `source_audit.json`, `requirements.txt` (`numpy==2.3.5`), check records, and `MANIFEST.json`. After verifying the manifest in Python 3.12, run:

```bash
python3 reproduce.py --scenario original --n 1000 --seed 1729 --out ../lee-2025-label-shift-check
```

The command validates all truth, conjugate-posterior, quadrature, and generated-table checks and exports `observed.csv` (`X1,X2,X3,R,Y_obs`, 1,000 rows) separately from `reference.json`.
