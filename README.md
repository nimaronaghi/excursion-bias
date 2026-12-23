# Excursion Bias

Excursion Bias is a Python study of stochastic processes in cosmology. It uses Monte Carlo simulations to measure how a change in background density affects the predicted abundance of dark matter haloes and cosmic voids. This response is called *bias*.

The same region can meet the criterion for collapse at several scales. How much does it matter if the model counts it more than once? In one interval, including repeat crossings raises the expected count by **4.3%** and reverses the sign of **quadratic bias**, the curvature of the response.

[Research note (PDF, 6 pages)](paper/note.pdf) · [Figures and data](docs/figures.md) · [Numerical method](docs/method.md) · [Quick start](#quick-start)

## Why the first crossing matters

Follow the density contrast averaged over a shrinking sphere around a fixed point. It traces a path as the variance $S$ increases. In excursion set theory, the first crossing of the collapse threshold (+1.686) sets the largest scale that qualifies as a halo. The path can [fall below the threshold and cross it again](docs/figures.md#1-first-upcrossing).

For $1 < S \le 1.5$, both counting rules predict more crossings in a slightly denser background. They disagree on whether that increase slows down or speeds up. The [main simulation](docs/results.md#a-bin-where-the-approximations-disagree) gives a quadratic bias of **−0.075 ± 0.006** for first hits. The analytic count of all upcrossings gives **+0.146**.

[![Quadratic halo bias across variance bins. In the highlighted interval, both first-hit estimates lie below zero and the all-upcrossings prediction lies above it.](results/quadratic.png)](docs/figures.md#2-quadratic-halo-response)

*The diamond marks a separate run on a finer grid. The Hertz approximation treats crossings as independent and overestimates the magnitude of the negative response. Uncertainties are ±1 Monte Carlo standard error in the text and ±1.96 in the plot.*

[Recompute this comparison from the saved batches](docs/reproduce.md#recompute-the-halo-example) or [inspect all ten bins](docs/results.md#all-ten-bins).

## Testing the halo and void results

A [void candidate](docs/voids.md) qualifies when the density falls to −2.81 without having reached an upper threshold on any larger scale. Lowering that threshold from collapse (+1.686) to turnaround (+1.06) excludes more paths and reverses the sign of the cumulative quadratic bias at $S=20$.

We selected the halo interval after the initial scan. For the [replication](docs/replication.md), we fixed the three targets, seeds and decision rule before generating 6,291,456 new paths. All three signs held up.

| Selection | Quadratic bias on the grid | Joint 95% interval for continuous monitoring |
|---|---:|---:|
| First halo crossing, $1 < S \le 1.5$ | −0.0867 | [−0.1460, −0.0290] |
| Void through $S=20$, collapse | +0.0325 | [+0.0040, +0.0612] |
| Void through $S=20$, turnaround | −0.0928 | [−0.1443, −0.0423] |

The [interval calculation](docs/ratio-bounds.md#a-separate-95-family) accounts for sampling uncertainty and crossings the grid may miss. Joint coverage applies to these three targets under the Gaussian model. In an [exploratory scan](docs/diagnostics.md), both cumulative void estimates were negative by $S=40$.

## How the simulation works

With a sharp Fourier cutoff, the density contrast in a Gaussian field follows [Brownian motion](excursion_bias/bridges.py) as the variance $S$ increases. This process is Markovian, so the current value alone determines the distribution at the next scale.

With a real-space spherical top hat and a power spectrum $P(k)\propto k^{-2}$, the density contrast is non-Markovian. For this spectrum, the [sampler](excursion_bias/walks.py) needs just one more variable, the slope of the path. Tracking both quantities gives the exact covariance at the grid points without storing entire trajectories.

The [halo](excursion_bias/estimators.py) and [void](excursion_bias/exits.py) estimators use **conditional Monte Carlo**. A single Gaussian offset shifts every point on a path equally. Integrating over it analytically gives the crossing probability $p(\Delta)$ and its derivatives under a uniform density shift $\Delta$. The quadratic bias is $b_2^{\rm L}=p''(0)/p(0)$. In the main run, integrating the offset reduced the standard error of quadratic bias by a [median factor of 4.18](docs/method.md#what-the-precision-ratio-depends-on) across ten bins compared with sampling it.

A [second solver](docs/dense.md) uses dense Cholesky factorization and finite differences on a coarser grid. It recovers all three signs. Both solvers model a single position in a Gaussian field. Applying the results to observed catalogues would require separate calibration.

## Quick start

Use Python 3.11 or later in an [active virtual environment](docs/reproduce.md#install-and-verify). Run these commands from the repository root. The saved batches let you check the results without rerunning the simulations.

```bash
python -m pip install .
python -m validation.verify
python -m excursion_bias.ratio_bounds results/replication
```

Look for `Matched 28 numerical files`. The last command prints `b2_lower` and `b2_upper` for the three rows above, labelled `halo`, `void` and `turn`.

To try the simulation, choose a new directory for each run.

```bash
excursion-bias runs/demo --batches 4 --size 2048 --step 0.06
python -m excursion_bias.analyze runs/demo
```

Open `runs/demo/summary.csv` for first-hit probabilities (`p`), linear bias (`b1`) and quadratic bias (`b2`) by variance bin. The demo uses 8,192 paths, so expect more sampling noise than in the [main run](results/main/run.json) with 8,388,608 paths.

See the [reproduction guide](docs/reproduce.md) for tests, plots and simulation settings, and [related work](docs/literature.md) for the research background and provenance. Please [cite the software](CITATION.cff) with the commit you used.
