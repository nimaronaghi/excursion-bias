# Literature review and research contribution

[First passage with correlated steps](walk-review.md) · [Which bias does a correlated walk measure?](bias-review.md) · [Void barriers and bias](void-review.md) · [Study results](results.md)

The three linked chapters cover **more than 100 studies** on excursion sets, Gaussian crossings, numerical methods, halo bias and cosmic voids. The review is organized around a specific scientific decision. If only a one-point trajectory generator is available, which bias statistic can be measured reliably and which physical interpretation is justified?

## A reading route

| Scientific question | Starting points | Consequence for this work |
|---|---|---|
| Which scale gets assigned to a fluctuation? | [Press & Schechter (1974)](https://articles.adsabs.harvard.edu/pdf/1974ApJ...187..425P) and [Bond et al. (1991)](https://articles.adsabs.harvard.edu/pdf/1991ApJ...379..440B) | Enforce survival at every earlier monitored scale. A one-scale Gaussian tail misses the history. |
| Does a smoother walk make the calculation easier? | [Peacock & Heavens (1990)](https://adsabs.harvard.edu/pdf/1990MNRAS.243..133P), [Maggiore & Riotto (2010)](https://arxiv.org/abs/0903.1249) and [Musso & Sheth (2014)](https://arxiv.org/abs/1401.8177) | Smooth filters add memory. For one particular spectrum the velocity restores a low-dimensional state. |
| How many of the upward crossings are returns? | [Musso & Sheth (2012)](https://arxiv.org/abs/1201.3876), [Nikakhtar et al. (2018)](https://arxiv.org/abs/1802.04207) and [Lindgren (2019)](https://doi.org/10.1214/18-STS662) | Compare the exact mean count, an independent-crossing survival model and simulated first hits in matched bins. |
| What is the relevant background? | [Paranjape & Sheth (2012)](https://arxiv.org/abs/1105.2261), [Musso, Paranjape & Sheth (2012)](https://arxiv.org/abs/1205.3401) and [Stücker et al.](https://arxiv.org/abs/2405.01950) | A long filtered mode perturbs the walk along a covariance profile. A rigid threshold shift measures a different derivative. |
| Can a numerical mass function be differentiated twice? | [Noorikuhani & Baghram (2026), section 3.1](https://arxiv.org/html/2611.24632v1) and [conditional integration for barrier problems](https://arxiv.org/abs/1111.4808) | Integrate a common shift analytically to obtain the quadratic response before averaging. |
| Is convergence in abundance sufficient? | [Delos (2024), Appendix A](https://arxiv.org/pdf/2311.17986#page=15) and [the monitoring review](walk-review.md#a-bound-on-missed-crossings) | A probability bound cannot simply be differentiated. Use a pathwise count inequality and a Gaussian score to control curvature. |
| How far does a one-point calculation reach? | [Desjacques, Jeong & Schmidt (2018)](https://arxiv.org/abs/1611.09787) and [Wisłocka et al. (2025)](https://arxiv.org/abs/2503.07735) | Spatial selection, tides, evolution and the mapping to halo mass remain independent sources of uncertainty. |

## What the experiment adds

The closest comparisons answer slightly different questions. The 2012 scale-dependent bias study already includes quadratic Hermite measurements. The 2014 Markov-velocity work supplies the essential covariance. The 2018 Cholesky work studies first-crossing rates and correlations between crossings. The November 2026 preprint compares Hertz and Stratonovich models against numerical multiplicities and linear bias, and explicitly discusses the challenge of higher-order derivatives. None of these ingredients is claimed as a new discovery here.

This repository connects them in a **finite-bin quadratic benchmark**. It identifies a common Gaussian intercept for the historical top-hat model, integrates the hit indicator and two derivatives, measures how much precision that buys, and gives a one-bin sign test with a separate allowance for missed crossings. A negative response where the all-upcrossing approximation is positive is a useful regression target for future approximations. A matched calculation with the full Stratonovich closure remains open in this repository.

The [void extension](voids.md) measures the change in cumulative quadratic response when the upper wall moves from collapse to turnaround. Its Brownian control has an exact sign constraint from the heat equation. A [separate repeat experiment](voids.md#separated-return) requires an intermediate return to zero and tests the corresponding Brownian renewal law. Neither event counts spatially identified centres.

## Search scope and limits

The review was conducted through **12 December 2026**. Searches combined *excursion set*, *non-Markovian trajectories*, *correlated steps*, *Markov velocities*, *first crossing*, *Hertz*, *Stratonovich*, *peak-background split*, *Hermite bias*, *separate universe*, *Rice formula*, *barrier monitoring* and *conditional Monte Carlo*. A separate void review followed two-barrier first passage, shell crossing, void-in-cloud suppression, volume conservation, void finders, separate-universe responses and survey calibration. The search followed relevant citations through arXiv, journal pages and archival records. The November 2026 study is treated as a preprint.

Priority went to primary sources that fix an equation, provide a numerical comparison, imply an independent test or change the interpretation. Journal and preprint versions of a paper count once. Chapter links point directly to sources at the relevant claims. This is a critical narrative review with a stated scope. It cannot establish that the estimator or the error argument has never appeared in another form.

## Research provenance

The original questions, handwritten calculations, thesis and archived simulation work come from Nima Ronaghi's MSc research under the supervision of Shant Baghram at Sharif University of Technology. The 2026 extension used AI assistance for literature synthesis, mathematical development, implementation, testing and technical writing. The new runs and derived quantities are identified separately from historical results. This is a reproducible research project without external peer review.
