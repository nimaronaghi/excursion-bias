# First crossings, recrossings and the sign of quadratic bias

[Methods](method.md) · [Error analysis](curvature.md) · [Recompute the highlighted bin](reproduce.md#recompute-the-halo-example) · [Bias recurrence](notebook.md)

We measure how a uniform background density shift changes the first-crossing probability across ten variance bins. The Hertz survival approximation cuts the root-mean-square error in linear bias from 0.1483 to 0.0715 relative to counting all upcrossings. At quadratic order the two approximations predict opposite signs in $1<S\le1.5$. We find a negative response in that bin, substantially smaller in magnitude than Hertz predicts.

![Linear and quadratic responses across ten bins with estimated precision gains](../results/precision.png)

The panels show dimensionless responses and the ratio of sampled to integrated Monte Carlo errors. Points are finite-bin quantities at geometric centres. [Full caption and vector figures](figures.md) · [Two-barrier results](voids.md)

## A bin where the approximations disagree

The smooth walk can cross the collapse threshold, fall below it and then cross again. A count of upward transitions gives credit for the return. First passage attributes that walk to its earliest crossing only. Hertz reduces the count by an approximate survival probability. Responses differentiate these history weights as well as the local crossing rate.

The barrier is $B=1.686$ and $P(k)\propto k^{-2}$. The table gives the mass or expected count and both fractional derivatives for the **same bin**. Quoted errors are one Monte Carlo standard error.

| Calculation for $(1,1.5]$ | Probability or count | Linear | Quadratic |
|---|---:|---:|---:|
| All upward crossings, Rice intensity | 0.046858 | +1.00457 | +0.14618 |
| Hertz survival | 0.043504 | +0.86827 | −0.32546 |
| First hit, main grid | 0.044945 | +0.94359 ± 0.00192 | −0.07475 ± 0.00629 |
| First hit, independent uniform grid | 0.044962 | +0.94417 ± 0.00282 | −0.08244 ± 0.01006 |

Counting every upcrossing changes the expected number by only about 4.3% relative to the main first-hit probability. Yet its curvature has the opposite sign. The difference illustrates why agreement in abundance does not establish accuracy for higher derivatives. The main run also gives $b_1^{\rm H}=1.17949$ and $b_2^{\rm H}=-0.11678$ for the environmental Hermite measurement at $S_0=0.004$. Comparing these directly to a uniform response would introduce a further window factor.

The highlighted bin was chosen **after inspecting the initial scan**. A new random stream, linear mesh and single-bin analysis tested it independently. The [curvature bound](curvature.md) includes early history and crossings between observations. Adding those upper allowances and three estimated sampling errors to the follow-up's unnormalized curvature gives about **−0.00118**.

A [later replication](replication.md) with a different state update and fresh paths gave −0.08673 ± 0.00802. Its simultaneous intervals apply only to this bin and two fixed void measurements.

## All ten bins

The [main table](../results/main/summary.csv) supplies errors, environmental responses, the sharp-k comparison, numerical diagnostics and the full-precision analytic predictions. In all ten bins the Rice quadratic response exceeds the measured first-hit value, with differences ranging from +0.133 to +0.221. Only the highlighted bin has opposite signs. The [narrow-bin experiment](diagnostics.md) shows how the location of the zero shifts. Adjacent rows are correlated. Use the [joint covariance](../results/main/covariance.csv) for combinations of bins.

| Variance interval | First-hit probability | Linear response | Quadratic response | Hertz quadratic |
|---|---:|---:|---:|---:|
| (0.5, 1] | 0.04107 | +1.8200 | +1.9677 | +1.7219 |
| (1, 1.5] | 0.04495 | +0.9436 | −0.0747 | −0.3255 |
| (1.5, 2] | 0.03973 | +0.5692 | −0.4248 | −0.6158 |
| (2, 3] | 0.06331 | +0.3005 | −0.4876 | −0.6042 |
| (3, 4] | 0.04768 | +0.1121 | −0.4618 | −0.5016 |
| (4, 6] | 0.06801 | −0.0165 | −0.3898 | −0.3842 |
| (6, 8] | 0.04735 | −0.1139 | −0.3193 | −0.2830 |
| (8, 12] | 0.06385 | −0.1775 | −0.2644 | −0.2082 |
| (12, 16] | 0.04269 | −0.2267 | −0.2202 | −0.1541 |
| (16, 20] | 0.03143 | −0.2518 | −0.1943 | −0.1262 |

For each model and response, take the square root of the unweighted mean of squared differences from the ten numerical estimates. Hertz yields **0.0715** for the linear coefficient versus **0.1483** for all upcrossings. For the quadratic coefficient the values are **0.1373** and **0.1834**. These are descriptive errors with equal weight per chosen bin. Changing the range, binning or weighting can change the ranking. In particular, for $(4,6]$ the Hertz quadratic estimate is close while its linear estimate is −0.1035 compared with −0.0165 from first passage. A lower average error across the ten bins therefore does not guarantee a better prediction in a specific bin.

## Numerical checks

| Check | Outcome |
|---|---|
| Common intercept integrated vs sampled, same residual walks | Standard error reduced by factors of 2.22–2.78 for linear bias and 3.22–5.14 for quadratic bias. The median quadratic factor is 4.18 at $a=0.125$ and 4.82 at $a=0.0625$. [Anchor sensitivity](method.md#what-the-precision-ratio-depends-on). |
| Paired estimator differences | Largest absolute standardized differences across ten bins are 1.67 for linear bias and 2.36 for quadratic bias. |
| Fine vs every second node on identical walks | Maximum absolute shifts are 0.000127 and 0.000186 or less, respectively. These are below 0.08 of the corresponding fine-grid Monte Carlo error. |
| Start moved from 0.125 to 0.0625 with an independent seed | Largest shifts are 1.89 and 2.21 combined standard errors or less. In the highlighted bin this noisier run gives −0.02642 ± 0.02097. |
| Cumulative hits at $S=20$ | 0.49895 ± 0.00017 on the main grid. The analytic bound on the additional population probability missed by that grid is 0.00160. |
| Exact finite-dimensional checks | Dense Cholesky whitening, two-node Gaussian quadrature, sharp-k reflection and barrier perturbations are in [the test suite](../tests). |

The small paired mesh shifts do not bound remaining derivative error. The cumulative probability bound is also not a derivative bound. That is why the selected bin has a separate calculation. No table is normalized to discard walks that have yet to cross.

## Relation to recent work

[Musso, Paranjape & Sheth (2012)](https://arxiv.org/abs/1205.3401) already study quadratic bias with correlated steps. [Noorikuhani & Baghram (2026), section 3.1](https://arxiv.org/html/2611.24632v1) explain why higher derivatives of sampled multiplicities are hard to resolve. We exploit the top-hat covariance to integrate out a common shift, evaluate both derivatives on fixed bins and check the sign after allowing for missed crossings. We have yet to test the full Stratonovich approximation.

Two natural extensions are to compare a matched pair-correlation closure in these bins and to test a realistic power spectrum against an independent spatial halo catalogue. The two-state sampler and the proof rely on this particular covariance. They would need to be revisited for either a new filter or a new spectrum.
