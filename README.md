# Excursion Bias

[![Numerical checks](https://github.com/nimaronaghi/excursion-bias/actions/workflows/checks.yml/badge.svg)](https://github.com/nimaronaghi/excursion-bias/actions/workflows/checks.yml)
[Research note · PDF](paper/note.pdf) · [All six figures](docs/figures.md) · [Equations](docs/equations.md) · [Reproduce](docs/reproduce.md) · [Literature review](docs/literature.md)

**How much does the history of a density fluctuation change what forms there?** This Python package follows a Gaussian density field as the smoothing radius shrinks. The first upward crossing selects a candidate dark matter halo. A first downward crossing can select a void, provided a larger surrounding region did not qualify for collapse first.

[![First upward crossing of a collapse threshold on a Brownian walk and on a smoother correlated walk. Histograms under the paths compare simulation to theory.](results/haloes.png)](docs/figures.md#1-first-upcrossing)

*The black paths illustrate first crossings. The bars use 2.10 million Brownian and 4.19 million correlated walks. The solid lines give exact first-passage theory on the left and a conditional Monte Carlo estimate on the right. The last row divides each difference by its standard error.* [Caption and data](docs/figures.md#1-first-upcrossing)

## Two tests of quadratic bias

**Haloes.** In the variance bin $1<S\le1.5$, counting all upcrossings raises the expected count by just **4.3%** relative to first hits. Yet it predicts a positive quadratic response, **+0.146**. First hits gave **−0.075 ± 0.006**, and an independent follow-up gave **−0.082 ± 0.010**. [Halo results](docs/results.md) · [Sign check](docs/curvature.md)

**Voids.** By variance 20, a collapse veto removes **30.06%** of Brownian lower crossings and **7.50%** of correlated ones. Moving the upper threshold from collapse to turnaround flips the correlated cumulative quadratic response from **+0.0358 ± 0.0021** to **−0.0944 ± 0.0025**. An independent 6,401-node experiment supports both signs after accounting for missed crossings. [Void results](docs/voids.md) · [Sign check](docs/void-bound.md)

[![First lower crossing before the upper collapse barrier, with histograms including and omitting the cloud veto](results/voids.png)](docs/figures.md#4-first-downcrossing)

*The orange paths hit the upper wall first and are vetoed. The dashed histogram comparison ignores earlier collapse. A separate [second-downcrossing experiment](docs/voids.md#separated-return) requires a return to the mean before the next entry.*

## Why the sign matters

For the lower-first probability $p_-(T,\Delta)$ through variance $T$, add a uniform shift $\Delta$ to the whole walk. The first two Lagrangian responses measure the slope and curvature of the relative abundance. In the continuous Brownian model with constant walls the heat equation fixes the sign,

```math
\begin{aligned}
b_n^{\rm L}(\le T)&=\frac{\partial_\Delta^n p_-(T,0)}{p_-(T,0)},\\
p_-(T,0)\,b_2^{\rm L}(\le T)&=2f_-(T)>0.
\end{aligned}
```

Here $f_-$ is the lower-exit density and $T$ is positive and finite. The correlated walk retains a slope, so this Brownian constraint no longer follows. [Derivation from the smoothing kernel](docs/equations.md) · [Response curves](docs/figures.md#5-cumulative-bias)

These are dimensionless, one-position Lagrangian statistics for $P(k)\propto k^{-2}$ and fixed barriers. Quoted errors are one Monte Carlo standard error. The halo comparison tests Rice counts and Hertz survival. The [Stratonovich closure](docs/equations.md#3-from-counts-to-survival) remains an open numerical comparison. The void sign change is specific to the cumulative horizon studied. It need not persist at larger variances or in individual radius bins. Predicting actual halo or void catalogues would require calibration.

### Do the signs survive missed crossings?

The [joint confidence calculation](docs/confidence.md) combines a finite-sample bound for the three confirmation estimates with separate allowances for missed crossings. All three curvature intervals exclude zero at a joint confidence level of at least 95% under independent Gaussian sampling. The bound covers these fixed targets, including both void barriers on shared paths.

## Implementation

- **Stream the trajectories.** An [exact two-state transition](excursion_bias/walks.py) for the top hat replaces a dense covariance factorization. Work grows linearly with the number of observed scales.
- **Integrate out one Gaussian variable.** [Running extrema](excursion_bias/estimators.py) and a [surviving interval](excursion_bias/exits.py) give hit probabilities and both derivatives on the same paths. At a monitoring start of 0.125 the sampled comparator’s error for quadratic halo bias was a median **4.18 times** the integrated error across ten bins. [Both errors depend on the start.](docs/method.md#what-the-precision-ratio-depends-on)
- **Verify independently.** [Tests](tests) compare against dense Cholesky whitening, Gaussian quadrature, Brownian bridges, two first-exit series and archived batches. The [error analysis](docs/void-bound.md) separates missed events from sampling noise.

## Run the checks

Use Python 3.11 or later in a virtual environment. The numerical checks run directly on the included batches.

```bash
python -m pip install ".[plots]"
python -m unittest discover -s tests -v
python -m excursion_bias.bounds
python -m excursion_bias.void_bound
python -m excursion_bias.confidence
python -m excursion_bias.figures
```

The installed `excursion-bias` command also runs the halo simulator. For a small fresh run use `python -m excursion_bias.simulate runs/demo` followed by `python -m excursion_bias.analyze runs/demo`. The [reproduction guide](docs/reproduce.md) gives the production commands, seeds, data schema and plotting instructions.

## Research record

The project extends [Nima Ronaghi’s MSc work at Sharif University of Technology](docs/notebook.md). The review covers [correlated first passage](docs/walk-review.md), [bias definitions](docs/bias-review.md) and [cosmic voids](docs/void-review.md). [Provenance and limitations](docs/literature.md#research-provenance) distinguish the original research and the AI-assisted extension. This computational study has not undergone journal peer review. Cite [CITATION.cff](CITATION.cff) and the commit used.
