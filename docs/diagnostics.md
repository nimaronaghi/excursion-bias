# Where does the quadratic response change sign?

[Halo results](results.md) · [Void results](voids.md) · [Simulation](../validation/diagnostics.py) · [Batch tables](../results/diagnostics) · [Analysis](../validation/diagnostic_report.py)

The two cloud thresholds give opposite signs at a variance horizon of 20. **At 40 both estimates are negative.** We extended the calculation to ask how much of the difference at 20 reflects the location of a zero in the response.

![On narrower halo bins the first-hit curve crosses zero before the all-upcrossing curve. Cumulative void bias crosses zero near variance 12 for turnaround and 28 for collapse.](../results/diagnostics/horizons.png)

[Vector figure](../results/diagnostics/horizons.pdf) · [Batch means](../results/diagnostics/scan.csv)

The points and curves show $b_2^{\rm L}=p''/p$. Panel (a) uses arithmetic bin midpoints. Panel (b) shows horizons 10 through 40, with circles at 20. Bars and bands span 1.96 pointwise Monte Carlo standard errors on either side. The horizons share paths, as do the two thresholds. The lines interpolate between samples.

## Changing the bin or horizon

We generated 4,194,304 fresh correlated walks in 128 batches. The grid starts at $a=0.0625$ and has 737 nodes. We included all quarter-unit edges through 20, the halo bin edges and each integer horizon through 40. Each gap has a multiple of four steps with $\Delta\ln S\le0.0125$. The [scan](../results/diagnostics/scan.csv) stores $p,p',p''$ by batch. The column `S` gives the right edge for halo bins and the cumulative horizon for voids.

- **Halo bins.** With width 0.1, the first-hit estimates change from $+0.0334\pm0.0342$ in $(1.1,1.2]$ to $-0.1042\pm0.0375$ in $(1.2,1.3]$. The first value is compatible with zero. Linear interpolation between bin midpoints places the sign change near 1.17 for first hits and 1.34 for the Rice count. Changing the binning changes the measured response.
- **Void horizons.** For the lower threshold $-2.81$, interpolation between integer horizons places the sign change near 11.9 with the turnaround threshold and 28.1 with the collapse threshold. Upper barriers therefore change when the estimated cumulative response becomes negative.

| Horizon | Collapse, $c=1.686$ | Turnaround, $c=1.06$ |
|---:|---:|---:|
| 10 | +0.17608 ± 0.00259 | +0.05323 ± 0.00294 |
| 20 | +0.03220 ± 0.00201 | −0.09581 ± 0.00236 |
| 30 | −0.00508 ± 0.00193 | −0.13142 ± 0.00224 |
| 40 | −0.02142 ± 0.00184 | −0.14742 ± 0.00205 |

Values use one standard error. These exploratory results apply to the monitored grid. The interpolated zeros are descriptive and have no simultaneous error bounds. The [fixed replication](replication.md) addresses one halo bin and two cumulative responses at 20. Its monitoring allowances do not transfer to the rest of this figure.

## Sampling and resolution checks

**Halo dispersion.** The ratio of the variance of batch means of $p''$ to the individual-path variance divided by batch size is 1.349 in the [original confirmation](../results/path-moments.csv) and 0.858 in the [replication](../results/replication/path-moments.csv). The corresponding collapse ratios are 1.052 and 0.805, and turnaround gives 1.055 and 1.104. The first halo value is unusually large. We retained the original batch standard error. The simultaneous bounds use individual-path variance, so they do not rely on the observed scatter of just 128 batch means.

**Temporal resolution.** Dropping every other node on the original 705-node halo grid gives a [paired difference](../results/diagnostics/decimation.csv) of $-0.00005985\pm0.00000122$ in $b_2^{\rm L}$, fine minus coarse. The effect is measurable, but small compared with the original sampling error of 0.01006. This reuses the same paths. The difference between two meshes does not bound the remaining continuum error.

**Brownian control.** We repeated all four channels with a different random number generator, keeping 64 batches of 32,768 paths. Each column compares a total to its analytic probability $p$ at 20 via $z=(k-Np)/\sqrt{Np(1-p)}$. The channels are correlated. We report all four values because the original upper-wall excess stood out.

| Channel | Original hits | Original $z$ | New hits | New $z$ |
|---|---:|---:|---:|---:|
| Upper | 1,482,816 | +2.83 | 1,480,747 | −0.31 |
| Lower | 1,110,127 | −1.26 | 1,111,397 | +0.50 |
| Lower before upper | 775,790 | −1.85 | 777,610 | +0.75 |
| Separated return | 124,229 | −1.18 | 124,508 | −0.36 |

The [fresh counts](../results/diagnostics/bridge.csv) do not reproduce the excess. The control uses the same [bridge implementation](../excursion_bias/bridges.py) in both runs. Agreement with analytic probabilities tests different information from replaying the same random stream.

## Comparing two generators on identical nodes

For a collapse veto through 20 we evaluated the [dense covariance method](dense.md) on every fourth node of the 637-node production mesh. All three calculations below therefore use the same 160 observation times. The [second dense sample](../results/validation/stride-followup.csv) was added after the [first](../results/validation/stride.csv) gave a probability 2.95 combined standard errors above the [production estimate](../results/exits/responses.csv). We report them separately.

| Calculation | Probability | Linear bias | Quadratic bias |
|---|---:|---:|---:|
| Production, stride four | 0.317318 ± 0.000211 | −0.44131 ± 0.00063 | +0.03588 ± 0.00212 |
| Dense, 2,097,152 paths | 0.318482 ± 0.000334 | −0.44107 ± 0.00090 | +0.03405 ± 0.00264 |
| Dense, 4,194,304 paths | 0.317777 ± 0.000216 | −0.44147 ± 0.00061 | +0.02993 ± 0.00204 |

Both dense probabilities are higher. The second difference is 1.52 combined standard errors. The largest quadratic discrepancy is −2.02 combined standard errors in the second run. Comparisons share the same production reference. These differences warrant reporting, but cannot isolate a systematic effect. A [deterministic test](../tests/test_diagnostics.py) propagates the innovation basis through all 637 nodes and recovers the target covariance at the 160 selected nodes.

We also sampled the Gaussian offset explicitly. For the first offset of each residual path, the first-exit decision from direct hit times agreed with membership in the analytic half-line on all 6,291,456 trajectories. Averaging 16 offset scores per residual path gave linear biases of $-0.44097\pm0.00152$ and $-0.44189\pm0.00113$. Their paired differences from finite differences were $+0.00010\pm0.00129$ and $-0.00042\pm0.00092$. The errors use independent residual batches. The 16 offsets are dependent through their common residual path.

## Reproduction

From the [repository root](reproduce.md#install-and-verify), inspect the archived measurements without changing any files.

```bash
python -m validation.diagnostic_report
python -m validation.stride_validate --report results/validation/stride.csv
python -m validation.stride_validate --followup --report results/validation/stride-followup.csv
```

To redraw the supplemental figure, [render it in a copy of the archive](reproduce.md#rebuild-the-tables-and-figures). To regenerate the samples themselves, use fresh destinations.

```bash
python -m validation.diagnostics runs/diagnostics --workers 4
python -m validation.stride_validate --output runs/validation/stride.csv
python -m validation.stride_validate --followup --output runs/validation/stride-followup.csv
```

The bridge and horizon experiments use Philox seeds `0xe8045fe3` and `0xe8045fe4` with a spawned child per batch. The [two dense comparisons](../validation/stride_validate.py) use `0xe8045fe5` and `0xe8045fe6` with separate Philox children for residuals and offsets. The decimation check reproduces PCG64 seed 702019. To summarize a fully regenerated tree, pass `runs` to `validation.diagnostic_report` after [rebuilding the original runs](reproduce.md) and [replication](replication.md).
