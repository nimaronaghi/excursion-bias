# Reproduce the experiment

[Study results](results.md) · [Source code](../excursion_bias) · [Batch data](../results) · [Mathematics](method.md)

Run commands from the repository root. A CPU and a Python environment are sufficient. The simulations use no external catalogues, credentials or network connections.

## Install and verify

Use an active virtual environment. For an environment close to the published one, use CPython 3.12 and the included numerical package versions.

```bash
python -m pip install -r requirements-replay.txt
python -m pip install --no-deps .
python -m unittest discover -s tests -v
python -m excursion_bias.bounds
python -m excursion_bias.legacy
```

Other supported versions can use `python -m pip install ".[plots,dev]"`. The tests recalculate both summary tables and covariance matrices from the **included batches** in temporary directories. The bounds command should report a quadratic response near −0.08244 and `upper_with_3se` near −0.001179. The legacy command reproduces the conditional histogram calibration.

Regenerate the two PNGs in `results/` with `python -m excursion_bias.figures`. Fonts and rasterization can differ by platform.

## Repeat the Monte Carlo runs

Use a fresh output location. The simulation refuses to overwrite existing runs. The analysis command rebuilds summary and covariance files in the selected run directory.

```bash
python -m excursion_bias.simulate runs/main --batches 256 --size 32768 --seed 20180612
python -m excursion_bias.analyze runs/main
python -m excursion_bias.simulate runs/early --batches 64 --size 32768 --anchor 0.0625 --seed 20190108
python -m excursion_bias.analyze runs/early
python -m excursion_bias.confirm runs/confirmation.csv
```

To evaluate the fresh follow-up table use

```python
from pathlib import Path
from excursion_bias.bounds import report

print(report(Path("runs/confirmation.csv")))
```

| Run | Independent residual draws | Start | Nodes | Mesh | Seed |
|---|---:|---:|---:|---|---:|
| [Main](../results/main/run.json) | 8,388,608 | 0.125 | 541 | Piecewise logarithmic through 20 | 20180612 |
| [Early start](../results/early/run.json) | 2,097,152 | 0.0625 | 609 | Piecewise logarithmic through 20 | 20190108 |
| [Confirmation](../excursion_bias/confirm.py) | 4,194,304 | 0.125 | 705 | Linear step 1/512 through 1.5 | 702019 |

All runs use $B=1.686$. The first two use environmental variance 0.004. The logarithmic mesh includes every bin boundary. The number of intervals between successive output edges is the smallest multiple of four keeping $\Delta\ln S\le0.01$. Subsampling every second and fourth point produces paired resolution checks. These are the same paths and do not increase the independent draw count. The confirmation uses 128 batches of 32,768 with the settings in `confirm.py`.

The published runs use float64 arithmetic, NumPy PCG64 and spawned streams. Keep batch size, seed, library versions and mesh unchanged for numerical replay. Small differences can arise from floating-point libraries. Use tolerances when comparing tables. The 32,768-path demo in the README is for inspecting the interface, with far greater noise than the main run.

## Data dictionary

- **`run.json`** records simulation settings, edges, strides, node count, RNG and numerical library versions.
- **`batches.csv`** has one row per batch, stride and bin. `p` is the average conditional probability and `d1`, `d2` the unnormalized derivatives with respect to added background. `sample_` uses a sampled intercept. `env_` uses the projected environmental moments. The interval is open at `lo` and closed at `hi`. Walks already high at the first node are excluded from subsequent bins. The first interval ends at 0.5 and is retained for cumulative probabilities.
- **`summary.csv`** reports common bins above 0.5. `b1` and `b2` divide pooled derivative means by pooled probability. `_se` is a one-standard-error estimate across independent batches. `paired_*_se` measures the error of integrated minus sampled. `fine_minus_x2_` and `fine_minus_x4_` use within-batch differences of the corresponding influence functions for the error. `environment_` labels Hermite-weighted responses. `sharp-k_`, `upcrossing_` and `hertz_` are analytic bin predictions. `cdf` includes the initial Gaussian tail. `cdf_miss_bound` bounds monitoring error for the population CDF at the upper edge.
- **`covariance.csv`** contains the 30 by 30 covariance of estimated probabilities, linear responses and quadratic responses across ten bins. Rows follow the exact order of the column headers. The joint covariance covers the fine integrated results only.
- **`confirmation.csv`** contains independent batch means for the single follow-up interval. `d2` is the unnormalized curvature used for the sign check. The table stores twelve significant digits.

## Adapting the calculation

Run `python -m excursion_bias.simulate --help` to change batch count, size, seed, starting variance, environment, log step or barrier. A smaller starting variance protects against missed early history but increases the variance of the likelihood weights. A very rare bin may require more samples. The solver rejects empty denominators. Check the cumulative deficit and paired resolution columns before interpreting a new run.

The confirmation proof and plots refer to the published settings. Changing the barrier or edges requires recomputing the early-time bound and updating the corresponding figures. The Gaussian window option in `certificate.py` evaluates a count bound only. The production generator implements the real-space top hat for spectral index −2.
