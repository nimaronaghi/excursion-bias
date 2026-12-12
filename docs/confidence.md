# Do the three signs survive a finite-sample check?

[Halo bound](curvature.md) · [Void bound](void-bound.md) · [Per-path moments](../results/path-moments.csv) · [Implementation](../excursion_bias/confidence.py)

**Yes, for the three fixed confirmation targets under the independent Gaussian model.** The following intervals combine a simultaneous Monte Carlo bound with deterministic allowances for unobserved crossings. They are in units of the **unnormalized** curvature $p''(0)$. Because $p(0)>0$, they also determine the sign of $b_2^{\rm L}=p''(0)/p(0)$. For its magnitude we [bound the probability and curvature together](ratio-bounds.md) under a separate error budget. The [fresh replication](replication.md) fixes that procedure before simulation.

| Target | Grid mean | Sampling radius | Monitoring adjustment | Combined interval |
|---|---:|---:|---:|---:|
| Halo, $1<S\le1.5$ | −0.00370673 | 0.00132615 | [−0.00113650, +0.00116187] | **[−0.006170, −0.001218]** |
| Void, $T=20$, $c=1.686$ | +0.00944930 | 0.00331448 | [−0.00552270, +0.00548488] | **[+0.000612, +0.018249]** |
| Void, $T=20$, $c=1.06$ | −0.02679334 | 0.00368050 | [−0.01038754, +0.01026119] | **[−0.040862, −0.012851]** |

The final endpoints are rounded outwards. The collapse case has the least clearance from zero. The lower wall is $-2.81$ in both void calculations. Run `python -m excursion_bias.confidence` to check the arithmetic from the included batch records.

## What is independent?

The halo bin and the two void configurations were selected from earlier explorations. Each follow-up fixed its targets, sample size, grid and seeds before generating the confirmation data. The halo estimate uses 4,194,304 residual walks on a 705-node grid. Both void estimates use the **same** 2,097,152 residual walks on a 6,401-node grid. The sampling unit is a single independent path, not a grid point, bin or threshold.

We chose this finite-sample check after examining the three-standard-error results. We replayed the original confirmation streams to recover the mean square of each individual-path score. The [replay code](../excursion_bias/path_moments.py) uses the existing seeds and exact same number of observations. Every replayed batch mean must match its archived first moment to rounding precision. A replay contributes zero new samples. No confidence claim is made for the exploratory scan, the full response curves or an inferred critical threshold.

## Bounding the raw score

Let $V=5a/6$ be the variance of the common intercept at the monitoring start $a$. Write $\phi$ for the standard normal density. The function $z\phi(z)$ attains its positive maximum at $z=1$ and its negative minimum at $z=-1$. Set $M=\phi(1)/V$.

- The conditional curvature of a cumulative lower-first probability is $-z\phi(z)/V$ at the final lower cutoff. Each draw lies in $[-M,M]$, so a valid range width is $R=2M$.
- The halo bin uses the difference of two endpoint scores. Bounding each term separately gives $[-2M,2M]$. We use the conservative width $R=4M$.

For a given target let $X_i$ denote these bounded independent scores. With all batches equal in size, averaging their stored means and mean squares gives the two sufficient empirical moments. The unbiased sample variance is

```math
s^2=\frac{n}{n-1}\left(\overline{X^2}-\bar X^2\right).
```

Apply [Maurer & Pontil (2009), theorem 4](https://arxiv.org/pdf/0907.3740#page=2) after scaling the score to the unit interval. Reversing its sign gives the other tail. Assign each of six tails risk $\alpha=0.05/6$. With $L=\ln(2/\alpha)=\ln(240)$ the symmetric radius is

```math
r=\sqrt{\frac{2s^2 L}{n}}+\frac{7R L}{3(n-1)}.
```

By a union bound, all three grid means lie within their respective intervals with probability at least 95% over independent draws, under the ideal sampling assumptions. No independence across targets is needed. The sample variances are 0.64451, 2.02098 and 2.50180 in table order. This bound uses the empirical variance of individual scores, which cannot be recovered by squaring batch means.

## Moving from a grid to continuous monitoring

For the halo bin denote the expected missed upcrossing count after the anchor through each endpoint by $D_l,D_r$. The [one-wall score argument](curvature.md) gives a correction between $-D/v$ and $D/v+D''$ for each endpoint, where $v=V$. Subtract the left endpoint from the right and set $C=(D_l+D_r)/V$. For the early-time adjustment use $E$ from the dyadic tail calculation. Reversing the endpoints gives the same absolute early allowance, since the hit probability bound is common to both. Hence

```math
-C-D_l''-E\le p_{\rm cont}''-p_{\rm grid}''
\le C+D_r''+E.
```

For the voids use the [signed two-wall inequality](void-bound.md#2-translate-the-common-intercept) and the absolute early allowance. Add the lower monitoring margin to $\bar X-r$ and the upper margin to $\bar X+r$. These are population inequalities, with no second sampling penalty.

The probability statement assumes independent exact Gaussian simulations, fixed confirmation targets and the stated process. The numerical implementation uses pseudorandom draws and double precision without directed rounding. The bound excludes model error and arithmetic error. It makes no statement about how often real void catalogues have a given sign.
