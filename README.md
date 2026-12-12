# Excursion Bias

[![Numerical checks](https://github.com/nimaronaghi/excursion-bias/actions/workflows/checks.yml/badge.svg)](https://github.com/nimaronaghi/excursion-bias/actions/workflows/checks.yml)

Excursion Bias is a Python package for measuring halo and void bias in excursion set theory. We simulate Gaussian density trajectories and use conditional Monte Carlo to measure how the probability of a first crossing responds to a change in background density.

[Paper (PDF)](paper/note.pdf) · [Methods](docs/method.md) · [Equations](docs/equations.md) · [Figures](docs/figures.md) · [Quick start](#quick-start)

## Quadratic halo bias

Quadratic bias measures the curvature of this response. For correlated walks in the variance bin $1<S\le1.5$, counting repeated crossings of the collapse threshold increases the expected count by **4.3%** and **reverses the sign of quadratic bias**. We measure **−0.075 ± 0.006** for first crossings, compared with **+0.146** for all upcrossings.

[![Quadratic halo bias versus variance. In the shaded bin, counting all upcrossings gives positive bias. Both independent first-crossing estimates are negative.](results/quadratic.png)](docs/figures.md#2-quadratic-halo-response)

*The right panel isolates the shaded bin. An independent run on a finer grid gives −0.082 ± 0.010. The Hertz approximation predicts the correct sign but overestimates the magnitude. Error bars show ±1.96 Monte Carlo standard errors. Text values use ±1 standard error.*

[Halo measurements](docs/results.md) · [First-crossing distributions](docs/figures.md#1-first-upcrossing) · [Monitoring error](docs/curvature.md)

## Void bias and the void-in-cloud effect

A void candidate must reach $-2.81$ before the surrounding region reaches the collapse threshold $+1.686$. By variance $S=20$, this rule excludes **30.06%** of first downcrossings for Markovian walks and **7.50%** for correlated walks.

[![Void selection in Markovian and correlated walks. Black trajectories reach the lower barrier first. Orange trajectories reach the upper barrier first and are excluded. Histograms compare first exits with and without this condition.](results/voids.png)](docs/figures.md#4-first-downcrossing)

*Black paths qualify. Orange paths cross the collapse threshold first. Dashed curves give the downcrossing density without the collapse condition.*

Lowering the upper threshold to the turnaround value $+1.06$ excludes an additional **3.55% of all correlated walks**. Removing this small population changes the cumulative quadratic bias at $S=20$ from **+0.0358 ± 0.0021** to **−0.0944 ± 0.0025**.

[Void measurements](docs/voids.md) · [Bias curves](docs/figures.md#5-cumulative-bias) · [Second downcrossings](docs/voids.md#separated-return)

## Quick start

From the repository root, use a virtual environment with Python 3.11 or later. Check the published results directly from the included batches.

```bash
python -m pip install ".[plots]"
python -m excursion_bias.bounds
python -m excursion_bias.confidence
```

The independent halo run gives `b2` ≈ `-0.08244`. The [joint 95% bounds](docs/confidence.md) on the halo and two void curvatures all exclude zero after accounting for sampling error and missed crossings.

For a small simulation, use a fresh output directory.

```bash
excursion-bias runs/demo --batches 4 --size 2048 --step 0.06
python -m excursion_bias.analyze runs/demo
```

This writes `summary.csv` and `covariance.csv` to `runs/demo`. See the [reproduction guide](docs/reproduce.md) for production settings, seeds, tests and plotting commands.

## Numerical method

We follow the density at one Lagrangian position as the smoothing radius shrinks and the variance $S=\sigma^2$ grows. For a background shift $\Delta$, the crossing probability $p$ defines the bias coefficients through the expansion

```math
\frac{p(\Delta)}{p(0)}
=1+b_1^{\rm L}\Delta+\frac{1}{2}b_2^{\rm L}\Delta^2+O(\Delta^3).
```

For a real-space top hat and $P(k)\propto k^{-2}$, our [two-state sampler](excursion_bias/walks.py) takes one update per scale. We integrate out a shared Gaussian shift to estimate [halo](excursion_bias/estimators.py) and [void](excursion_bias/exits.py) probabilities and their derivatives on the same paths. Starting at $S=0.125$, this cuts the standard error of quadratic halo bias by a [median factor of 4.18](docs/method.md#what-the-precision-ratio-depends-on) across ten bins relative to sampling the shift.

For a Markovian walk with fixed barriers, the [backward heat equation](docs/voids.md#why-the-brownian-comparison-is-decisive) forces cumulative quadratic void bias to stay positive. Our sign reversal for correlated walks applies to the cumulative probability through $S=20$. Predictions for observed voids in radius bins require additional calibration.

## Related work and citation

[Related work](docs/literature.md) covers [correlated first passage](docs/first-passage.md), [Lagrangian bias](docs/lagrangian-bias.md) and [void selection](docs/void-selection.md). We test the Rice and Hertz predictions here. A comparison with the full [Stratonovich approximation](docs/equations.md#3-from-counts-to-survival) remains open.

Please cite [Excursion Bias](CITATION.cff) with the commit used for your analysis.
