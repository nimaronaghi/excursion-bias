# Excursion Bias

[![Numerical checks](https://github.com/nimaronaghi/excursion-bias/actions/workflows/checks.yml/badge.svg)](https://github.com/nimaronaghi/excursion-bias/actions/workflows/checks.yml)
[Results](docs/results.md) · [Derivation](docs/method.md) · [Reproduce](docs/reproduce.md) · [Literature review](docs/literature.md)

**A Monte Carlo experiment in how dark matter haloes form.** In excursion set theory, a density fluctuation can cross a collapse threshold several times as the smoothing scale changes. Only its first crossing assigns a halo mass. How much does counting the returns change the prediction?

In one variance bin, counting every upward crossing changed the expected count by just **4.3%** but reversed the sign of the quadratic response to a background density shift. The all-upcrossing prediction is **+0.146**. First crossings gave **−0.075 ± 0.006**, and a separate finer-grid run gave **−0.082 ± 0.010**. Errors here are one Monte Carlo standard error.

![For variance between 1 and 1.5, the all-upcrossing model predicts a positive quadratic response. First crossings on two independent grids give negative responses.](results/quadratic.png)

This is a controlled result for a Gaussian field, a real-space top hat, $P(k)\propto k^{-2}$ and a constant barrier of 1.686. The bin was selected in an initial scan and checked with independent simulations. The [error analysis](docs/curvature.md) covers crossings that can occur between samples. Applying the result to actual halo catalogues would require additional calibration.

## How it works

- **Simulate the correlated process.** An exact [two-variable update](excursion_bias/walks.py) replaces a dense covariance factorization for this spectrum. Work per trajectory grows linearly with the number of samples.
- **Differentiate analytically.** Integrating a [shared Gaussian component](excursion_bias/estimators.py) gives both response orders from running maxima. The sampled estimator's standard error was **4.18 times** the integrated estimator's error for quadratic bias, taking the median ratio across ten bins.
- **Check the result.** The [tests](tests) use dense Cholesky whitening, independent Gaussian quadrature, analytic limits and full regeneration of the reported tables from batch data.

## Run it

From the repository root with Python 3.11 or later in an active virtual environment, install the package and verify the sign check from the included data.

```bash
python -m pip install .
python -m excursion_bias.bounds
python -m unittest discover -s tests -v
```

To generate a small experiment with a fresh output directory, run

```bash
python -m excursion_bias.simulate runs/demo
python -m excursion_bias.analyze runs/demo
```

Open `runs/demo/summary.csv` for the estimates. The [reproduction guide](docs/reproduce.md) lists every seed, the three production commands, optional plotting dependencies and the data schema.

## Research background

The project extends [Nima Ronaghi's MSc work at Sharif University of Technology](docs/notebook.md) from linear bias to a tested quadratic response. The [first-passage review](docs/walk-review.md) covers correlated trajectories and numerical monitoring. The [bias review](docs/bias-review.md) distinguishes uniform perturbations from smoothed environments. The [research record](docs/literature.md) places the new calculation alongside prior work and states its limitations.

This repository is a computational research report. For citations, see [CITATION.cff](CITATION.cff) and include the commit used.
