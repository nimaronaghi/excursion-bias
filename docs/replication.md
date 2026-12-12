# Replicating the three quadratic bias measurements

[Protocol commit](https://github.com/nimaronaghi/excursion-bias/commit/895c667ec05734b3e86a788c74b6484025dc6835) · [Halo batches](../results/replication/confirmation.csv) · [Void batches](../results/replication/exits/check.csv) · [Score moments](../results/replication/path-moments.csv)

The fresh sample reproduces all three signs. We report every outcome of the [fixed protocol](#protocol), separately from the original experiments.

| Selection | Monitored probability | Monitored quadratic bias ± 1 SE | Joint interval for continuum bias |
|---|---:|---:|---:|
| Halo, $1<S\le1.5$ | 0.044978 | −0.08673 ± 0.00802 | [−0.145998, −0.029033] |
| Void through 20, collapse | 0.317200 | +0.03253 ± 0.00278 | [+0.004003, +0.061181] |
| Void through 20, turnaround | 0.281595 | −0.09281 ± 0.00404 | [−0.144269, −0.042319] |

The last column gives simultaneous intervals for the normalized response $b_2^{\rm L}=p''/p$, rounded outwards. They include uncertainty in both quantities and the monitoring corrections. The grid estimates use the ratio of batch means. Their standard errors use the paired variation of the numerator and denominator. They describe sampling uncertainty alone. The collapse interval is the closest to zero.

The 95% joint coverage applies to this family of three fixed targets under independent Gaussian sampling in exact arithmetic. The two void estimates share paths, which the union bound permits. The result does not constrain the sign in other bins, different spectra, moving barriers or observational catalogues. The independent state update checks the simulation implementation. It shares the analytical monitoring argument with the original experiment.

## Protocol

We fixed this design after seeing the original results and before generating these additional paths. This is a versioned internal protocol. It has no external registration. The original protocol required reporting any inconclusive or reversed sign. We retained all three outcomes without additional sampling or pooling with earlier runs.

- **Targets.** For the scale-free top hat at a single position under a uniform shift, we predict negative quadratic bias for the first halo hit in $(1,1.5]$, positive cumulative lower-first bias by 20 with collapse at 1.686, and negative cumulative lower-first bias by 20 with turnaround at 1.06. We hold the lower wall at $-2.81$.
- **Sampling.** Use the 705-node and 6,401-node confirmation meshes, respectively. Spawn 128 and 64 Philox streams of 32,768 paths each. The seeds `0xe8045fe1` and `0xe8045fe2` append experiment numbers to the short hash of the audited commit. Share paths between the two void thresholds. Include all 6,291,456 new paths.
- **Estimator.** Use the residual-density update and cumulative maximum in [the replication solver](../validation/replicate.py). Integrate the common Gaussian offset at the end of the trajectory. Accumulate probabilities, first and second derivatives and individual squared curvatures.
- **Decision rule.** Apply [the twelve-tail construction](ratio-bounds.md) once at family risk 0.05 to these fresh data. Use Hoeffding probability radii with $\ln 240$, empirical Bernstein curvature radii with $\ln 480$, and the same deterministic early and in-grid monitoring allowances. Report the resulting normalized intervals for every target. An interval containing zero is inconclusive. An interval wholly on the opposite side contradicts the predicted sign. Numerical implementation checks are separate from this decision.

## Independent state update

With $r=s/t$, set $\mu=(1+r+r^2)/3$, $m_2=(1+r+r^2+r^3+r^4)/5$ and $k^2=(15/8)(t-s)/m_2$. We evolve residual height $y=\delta-A$ and slope variable $J$. The anchor uses $J_a\sim N(0,3a/8)$ and $y_a=2J_a/3$. Draw independent standard normals $g,h$ for each update.

```math
\begin{aligned}
J_t &= r^2 J_s+k m_2 g,\\
y_t &= y_s+(1-r^2)J_s
       +k[(\mu-m_2)g+\sqrt{m_2-\mu^2}\,h].
\end{aligned}
```

This factors the same joint Gaussian innovation in a different order. For each void, the conditional lower-exit cutoff is the maximum over nodes of the minimum of the lower-hit and upper-survival cutoffs, as in the [dense construction](dense.md). This avoids the production solver's interval updates. Both solvers assume the same covariance, use the same analytic offset and depend on the same monitoring proof.

## Reproduction

Inspect the archived intervals with `python -m excursion_bias.ratio_bounds results/replication`. The [tests](../tests/test_replication.py) reconstruct the covariance from innovation basis vectors and replay the first batch of each stream. The [data checks](../validation/verify.py) cover the complete tables. For a fresh replay run the following commands from the repository root. The worker count affects scheduling only.

```bash
python -m validation.replicate runs/replication --workers 4
python -m excursion_bias.ratio_bounds runs/replication
```
