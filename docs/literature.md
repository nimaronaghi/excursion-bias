# Research design and related work

[First passage with correlated steps](first-passage.md) · [Which bias does a correlated walk measure?](lagrangian-bias.md) · [Void barriers and bias](void-selection.md) · [Study results](results.md)

We test how much earlier crossings change the response of halo and void abundances to a uniform density shift. We keep the power spectrum, selection rules and variance bins explicit so that we can trace a discrepancy to the walk, the approximation or the measurement. Our principal observables are [quadratic halo bias in a fixed bin](results.md#a-bin-where-the-approximations-disagree) and [cumulative void bias under two upper thresholds](voids.md#what-changed-at-variance-20).

## From physical assumptions to numerical tests

| Question | Related work | Experimental choice |
|---|---|---|
| Which scale gets assigned to a fluctuation? | [Press & Schechter (1974)](https://articles.adsabs.harvard.edu/pdf/1974ApJ...187..425P) and [Bond et al. (1991)](https://articles.adsabs.harvard.edu/pdf/1991ApJ...379..440B) | Enforce survival at every earlier monitored scale. A one-scale Gaussian tail misses the history. |
| Does a smoother walk make the calculation easier? | [Peacock & Heavens (1990)](https://adsabs.harvard.edu/pdf/1990MNRAS.243..133P), [Maggiore & Riotto (2010)](https://arxiv.org/abs/0903.1249) and [Musso & Sheth (2014)](https://arxiv.org/abs/1401.8177) | Smooth filters add memory. For one particular spectrum the velocity restores a low-dimensional state. |
| How many of the upward crossings are returns? | [Musso & Sheth (2012)](https://arxiv.org/abs/1201.3876), [Nikakhtar et al. (2018)](https://arxiv.org/abs/1802.04207) and [Lindgren (2019)](https://doi.org/10.1214/18-STS662) | Compare the exact mean count, an independent-crossing survival model and simulated first hits in matched bins. |
| What is the relevant background? | [Paranjape & Sheth (2012)](https://arxiv.org/abs/1105.2261), [Musso, Paranjape & Sheth (2012)](https://arxiv.org/abs/1205.3401) and [Stücker et al.](https://arxiv.org/abs/2405.01950) | A long filtered mode perturbs the walk along a covariance profile. A rigid threshold shift measures a different derivative. |
| Can a numerical mass function be differentiated twice? | [Noorikuhani & Baghram (2026), section 3.1](https://arxiv.org/html/2611.24632v1) and [conditional integration for barrier problems](https://arxiv.org/abs/1111.4808) | Integrate a common shift analytically to obtain the quadratic response before averaging. |
| Is convergence in abundance sufficient? | [Delos (2024), Appendix A](https://arxiv.org/pdf/2311.17986#page=15) and [our monitoring bound](first-passage.md#a-bound-on-missed-crossings) | A probability bound cannot simply be differentiated. Use a pathwise count inequality and a Gaussian score to control curvature. |
| How far does a one-point calculation reach? | [Desjacques, Jeong & Schmidt (2018)](https://arxiv.org/abs/1611.09787) and [Wisłocka et al. (2025)](https://arxiv.org/abs/2503.07735) | Spatial selection, tides, evolution and the mapping to halo mass remain independent sources of uncertainty. |

## Quadratic response at fixed variance

[Musso, Paranjape & Sheth (2012)](https://arxiv.org/abs/1205.3401) measured quadratic bias with Hermite polynomials. [Musso & Sheth (2014)](https://arxiv.org/abs/1401.8177) derived the Markov velocity model we use for the top-hat covariance. [Nikakhtar et al. (2018)](https://arxiv.org/abs/1802.04207) studied correlated crossing rates with Cholesky sampling. The [November 2026 preprint](https://arxiv.org/html/2611.24632v1) compares Hertz and Stratonovich predictions for multiplicity and linear bias, and identifies the numerical difficulty of higher derivatives.

We address that numerical problem by [integrating a common Gaussian shift](method.md) before averaging over paths. This gives the first-hit probability and both derivatives in the same variance bin. In $1<S\le1.5$, counting returns changes the abundance by 4.3% but reverses the sign of the quadratic response. We [bound the effect of missed crossings](curvature.md) on that sign directly. The calculation tests the Rice and Hertz predictions. A matched comparison with the full Stratonovich closure remains open.

For [voids](voids.md), we vary the upper threshold on the same paths and isolate [the histories removed by the stricter selection](voids.md#which-paths-carry-the-curvature). Their positive curvature explains the change in sign at $S=20$. The Brownian control provides an exact sign constraint from the heat equation. In a separate [second-downcrossing experiment](voids.md#separated-return) we require an intermediate return to zero and test the Brownian renewal law. These probabilities describe random Lagrangian positions. Interpreting them as counts of spatially identified centres requires a model for that selection.

## Sources and scope

We draw on more than 100 studies available through 12 December 2026. We searched arXiv and journal archives and followed citations on correlated first passage, Markov velocities, Hertz and Stratonovich approximations, the peak-background split, Hermite bias, separate-universe calibration, the Rice formula, barrier monitoring and conditional Monte Carlo. For voids we traced two-barrier solutions, shell crossing, volume conservation, tracer selection, void finders and survey calibration.

We cite primary sources alongside the equations, numerical comparisons and physical assumptions they support. We count preprint and journal versions once. Equation and figure references follow the linked versions. We make no priority claim for the estimator or the error bounds.

## Research provenance

The [barrier recurrence](notebook.md) connects the original analytical calculation to the current estimators. We generated the reported measurements with the [published simulation settings](reproduce.md). We used AI assistance for literature synthesis, mathematical development, implementation, testing and technical writing. This work has not undergone journal peer review.
