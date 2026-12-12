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

Rebuild the two exit tables with `python -m excursion_bias.void_stats`. Regenerate the PDF and PNG figures with `python -m excursion_bias.figures`. The rendering command regenerates illustrative walks only. It reads the numerical estimates from the included summaries and batches. These default commands overwrite the derived plots and summaries. To keep the archive intact, copy `results` to a fresh location and pass that directory to `excursion_bias.figures` and its `exits` subdirectory to `excursion_bias.void_stats`. Fonts and rasterization can differ by platform. See [figure sources and captions](figures.md) and the [two-barrier replay commands](#two-barrier-runs).

## Independent checks

Run `python -m validation.verify` at the repository root to verify the [numerical archive](../validation/checksums.sha256). The checker normalizes line endings and hashes uncompressed data. A match establishes file identity within this convention. A different numeric library may produce scientifically equivalent results with different hashes. The workflow regenerates all six summary and covariance tables in a clean directory from the archived batches. It then runs `python -m validation.compare runs/replay` to compare labels, counts, shapes and floating-point values against the archive.

- [Dense covariance experiment](dense.md) uses fresh Philox draws, Cholesky factorization and finite differences on a coarser grid.
- [Normalized bias intervals](ratio-bounds.md) include uncertainty in the denominator as well as missed crossings.
- [Replication protocol](replication.md) fixes new streams and the decision rule before simulation on the confirmation grids.
- [Exploratory checks](diagnostics.md) extend the horizon to 40, narrow the halo bins and repeat the Brownian and dense controls.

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

The original production runs use float64 arithmetic, NumPy PCG64 and spawned streams. The independent simulations in `validation/` use Philox. Keep batch size, seed, library versions and mesh unchanged for numerical replay. Small differences can arise from floating-point libraries. Use tolerances when comparing tables. The README demo uses four batches of 2,048 paths (8,192 paths). It illustrates the interface and is much noisier than the main run. The default simulator settings use eight batches of 4,096.

## Data dictionary

- **`run.json`** records simulation settings, edges, strides, node count, RNG and numerical library versions.
- **`batches.csv`** has one row per batch, stride and bin. `p` is the average conditional probability and `d1`, `d2` the unnormalized derivatives with respect to added background. `sample_` uses a sampled intercept. `env_` uses the projected environmental moments. The interval is open at `lo` and closed at `hi`. Walks already high at the first node are excluded from subsequent bins. The first interval ends at 0.5 and is retained for cumulative probabilities.
- **`summary.csv`** reports common bins above 0.5. `b1` and `b2` divide pooled derivative means by pooled probability. `_se` is a one-standard-error estimate across independent batches. `paired_*_se` measures the error of integrated minus sampled. `fine_minus_x2_` and `fine_minus_x4_` use within-batch differences of the corresponding influence functions for the error. `environment_` labels Hermite-weighted responses. `sharp-k_`, `upcrossing_` and `hertz_` are analytic bin predictions. `cdf` includes the initial Gaussian tail. `cdf_miss_bound` bounds monitoring error for the population CDF at the upper edge.
- **`covariance.csv`** contains the 30 by 30 covariance of estimated probabilities, linear responses and quadratic responses across ten bins. Rows follow the exact order of the column headers. The joint covariance covers the fine integrated results only. We use it for linear combinations. Inverting a noisy estimate can bias a fit. For 30 jointly Gaussian components measured in 64 or 256 independent batches, the [Hartlap et al. correction, eq. 17](https://arxiv.org/pdf/astro-ph/0608064#page=3) would multiply the inverse by $32/63$ or $224/255$, respectively. Our ratio influences depend on estimated means, so these factors are illustrative. None of our results uses an inverse sample covariance.
- **`confirmation.csv`** contains independent batch means for the single follow-up interval. `d2` is the unnormalized curvature used for the sign check. The table stores twelve significant digits.

## Adapting the calculation

Run `python -m excursion_bias.simulate --help` to change batch count, size, seed, starting variance, environment, log step or barrier. A smaller starting variance protects against missed early history but increases the variance of the likelihood weights. A very rare bin may require more samples. The solver rejects empty denominators. Check the cumulative deficit and paired resolution columns before interpreting a new run.

The confirmation proof and plots refer to the published settings. Changing the barrier or edges requires recomputing the early-time bound and updating the corresponding figures. The Gaussian window option in `certificate.py` evaluates a count bound only. The production generator implements the real-space top hat for spectral index −2.

## Two-barrier runs

Run these from the repository root in a fresh destination. To use a smaller ensemble for exploration, omit the `--size` and `--batches` flags on the first three commands. For the published comparison, use the full commands. The fixed fine-grid check takes substantially longer.

```bash
python -m excursion_bias.void_run runs/exits top --size 32768 --batches 128 --workers 4
python -m excursion_bias.void_run runs/exits early --size 32768 --batches 32 --workers 4
python -m excursion_bias.void_run runs/exits sharp --size 32768 --batches 64
python -m excursion_bias.void_stats runs/exits
python -m excursion_bias.void_confirm runs/exits/check.csv
python -m excursion_bias.void_bound runs/exits/check.csv
python -m excursion_bias.path_moments runs/path-moments.csv --workers 4
python -m excursion_bias.confidence runs
```

| Run | Seed | Independent paths | Monitoring |
|---|---:|---:|---|
| [Top hat](../results/exits/top.json) | 800193 | 4,194,304 | 637 nodes from 0.0625 |
| [Earlier start](../results/exits/early.json) | 607721 | 1,048,576 | 693 nodes from 0.03125 |
| [Sharp k](../results/exits/sharp.json) | 435743 | 2,097,152 | 320 Brownian bridge steps from zero |
| [Independent confirmation](../excursion_bias/void_confirm.py) | 594163 | 2,097,152 | 6,401 geometric nodes from 0.055 |

The `path_moments` command regenerates [individual-path second moments](../results/path-moments.csv) directly from fixed seeds. The `confidence` command compares them to the single-wall `runs/confirmation.csv` and the two-wall `runs/exits/check.csv` before calculating [joint curvature bounds](confidence.md). Worker count changes concurrency only. All streams are spawned in batch order. Use `--workers 1` for serial replay. The upper limit for the two-barrier runs is 20. For the first two runs, each interval between reporting edges uses the smallest multiple of four subdivisions keeping $\Delta\ln S\le0.0125$. An exceedance at the first node is included in the first reported bin. The [Brownian bridge error bound](../excursion_bias/bridges.py) concerns the joint event flags. Top-hat monitoring receives a [separate treatment](void-bound.md).

Each compressed CSV stores equal-size batch statistics on bins of width 0.25. Read them with `numpy.genfromtxt(path, names=True, delimiter=",")`. Each `*_hits` entry is a sampled count. Each `*_p`, `*_d1` and `*_d2` is an average integrated weight or its unnormalized derivative, never a ratio. The rows for the four channels share paths within a batch. The fine confirmation CSV stores cumulative weights over the entire interval for collapse and turnaround only.

- [histograms.csv](../results/exits/histograms.csv) stores bin masses. Divide by the bin width for a density. The `integrated_or_exact` column gives Brownian theory or a top-hat integrated estimate when available. Repeat has no top-hat integrated comparator. The two Wilson columns give pointwise approximate 95% probability limits for sampled hits. At zero hits the plug-in standard error is zero but the upper limit is positive.
- [responses.csv](../results/exits/responses.csv) stores bin probabilities and normalized responses with estimated errors. The `0,20` rows are cumulative. In `A_vs_B` rows, `p` means the fractional change $p_A/p_B-1$, while `b1` and `b2` give absolute differences. Paired influence functions retain covariance. Zero errors in `sharp_exact` denote analytic values. A ratio with zero estimated denominator is undefined. In a rare simulated bin a zero paired error can mean the sample resolves no difference. For example, no early-start batch resolves a loss from the collapse veto in the first reported response bin. Use the fixed-horizon comparisons for inference.
- `halo` and `lower` are one-wall events. `void` uses $d=2.81,c=1.686$. `turn` changes $c$ to 1.06. `eds` changes $d$ to 2.717. `coarse` observes every fourth node of the main two-wall history. `repeat` requires a lower hit, return to zero and new lower hit, with no cloud veto.

The additional `extra_veto` row in each full-horizon comparison contains histories accepted by the collapse rule but lost to turnaround. Its probability and derivatives are paired differences before division.

To redraw **from fresh production runs**, create both the halo and void tables under `runs/` as above, then run `python -m excursion_bias.figures runs`. Captions describe the published settings. The [illustration module](../excursion_bias/display_walks.py) generates separate paths. Figure 1 uses seed 1729, figure 4 uses 3203 and figure 6 uses 778. The chosen path indices appear in [plates.py](../excursion_bias/plates.py).

The PDF note is typeset from [paper/note.tex](../paper/note.tex) with `tectonic paper/note.tex` at the repository root. It uses the six PDF plates and the standard LaTeX packages in the source. The source also resolves figure paths when compiled from the `paper` directory. Tectonic may download fonts or packages on its first invocation. The prose, tables and captions describe the published runs and are maintained separately from the numeric regeneration.
