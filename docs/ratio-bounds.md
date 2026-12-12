# Joint bounds on normalized quadratic bias

[Curvature check](confidence.md) · [Halo monitoring](curvature.md) · [Void monitoring](void-bound.md) · [Implementation](../excursion_bias/ratio_bounds.py) · [Tests](../tests/test_ratio_bounds.py)

How uncertain is the **magnitude** of the quadratic bias after allowing for missed crossings? We estimate a probability $p=p(0)$ and its second derivative $p''=p''(0)$ under a uniform shift of the density. The quadratic Lagrangian bias is $b_2^{\rm L}=p''/p$. The uncertainty in the denominator matters even when the sign is clear.

We designed this **post hoc sensitivity calculation** after examining the original confirmation results. The table here uses those original paths. We subsequently fixed the procedure and [tested it on fresh paths](replication.md). For the three fixed events below, we construct simultaneous intervals for all six population quantities, then divide. The reported intervals allow for continuous monitoring back to zero in the scale-free, real-space top-hat model.

| First-crossing event | Probability $p$ | Curvature $p''$ | Quadratic bias $b_2^{\rm L}$ |
|---|---:|---:|---:|
| Halo, $1<S\le1.5$ | [0.044134, 0.045805] | [−0.006253, −0.001135] | **[−0.141672, −0.024790]** |
| Void through $S=20$, collapse veto | [0.316188, 0.318726] | [+0.000404, +0.018457] | **[+0.001269, +0.058371]** |
| Void through $S=20$, turnaround veto | [0.280565, 0.283181] | [−0.041092, −0.012621] | **[−0.146459, −0.044571]** |

We divide before rounding the displayed endpoints outwards. The collapse case remains the closest to zero. The width of these intervals shows why a precise estimate on a monitoring grid need not give a comparably precise continuum magnitude.

Run `python -m excursion_bias.ratio_bounds` from the repository root. To use fresh confirmation tables, run `python -m excursion_bias.ratio_bounds runs` after following the [reproduction instructions](reproduce.md#two-barrier-runs).

## A separate 95% family

The [curvature-only calculation](confidence.md) divides 5% error probability among six tails. Here we start again with 5% and allocate $\alpha=0.05/12$ per tail, covering two tails each for three probabilities and three curvatures. In particular we recompute the curvature intervals with this smaller tail risk.

Under independent exact Gaussian sampling with the targets, sample sizes, grids and interval procedure fixed, a union bound gives at least 95% simultaneous coverage **within this calculation**. This guarantee does not extend to both analyses jointly, to choosing an interval procedure based on its outcome, or to all bins explored. We present this calculation separately to show how the conclusions depend on propagating denominator uncertainty. It supplies no independent replication.

## Sampling error on the grid

Each residual path supplies a conditional probability $W_i\in[0,1]$ and a conditional second derivative $X_i$. We average the equal-size batches in [confirmation.csv](../results/confirmation.csv) and [check.csv](../results/exits/check.csv). There are $n=4{,}194{,}304$ paths for the halo bin and $n=2{,}097{,}152$ shared by the two void events. Dependence between $W_i$ and $X_i$ or between veto choices is allowed.

Apply [Hoeffding's inequality, Maurer & Pontil (2009), theorem 1](https://arxiv.org/pdf/0907.3740#page=1) to $W_i$ and $1-W_i$. The radius for the grid probability is

```math
r_p=\sqrt{\frac{\ln(1/\alpha)}{2n}}
    =\sqrt{\frac{\ln 240}{2n}}.
```

For $X_i$ use the [per-path second moments](../results/path-moments.csv) and the [bounded Gaussian score](confidence.md#bounding-the-raw-score). At monitoring start $a$, put $V=5a/6$ and let $\phi$ denote the standard normal density. A valid range width is $R=4\phi(1)/V$ for the halo bin and $R=2\phi(1)/V$ for each cumulative void probability. With unbiased sample variance $s_X^2$ of individual scores, [theorem 4 of the same paper](https://arxiv.org/pdf/0907.3740#page=2) gives the two-sided radius by applying the one-sided bound in both directions,

```math
r_{p''}=\sqrt{\frac{2s_X^2\ln 480}{n}}
             +\frac{7R\ln 480}{3(n-1)}.
```

The logarithm differs because the empirical Bernstein bound uses $2/\alpha$. Both intervals use the same risk per tail.

## Passing to continuous monitoring

Write $D_B(t)$ for the expected count of continuous upcrossings of $B$ minus observed upward transitions **after** $a$ through $t$. We include the starting height in both first-hit decisions. For a lower wall at $-d$ reflect the path and use $D_d(t)$. Let $\mathcal R_B(a)$ be the [mean upcrossing count from zero](first-passage.md#a-closed-form-with-linear-evaluation-cost) through $a$.

**Halo.** Each missed cumulative first hit requires an unobserved upcrossing. Subtract the cumulative probabilities at $l=1$ and $h=1.5$. Restoring the earlier history can change the bin indicator only if the path hit by $a$. With $B=1.686$ and $q=\mathcal R_B(a)$,

```math
-D_B(l)-q\le p_{\rm cont}-p_{\rm grid}\le D_B(h)+q.
```

**Voids.** The event is a first exit through $-d=-2.81$ before the upper wall $c=1.686$ or $1.06$, through $T=20$. A missed upper crossing can remove a grid candidate. A missed lower crossing can add one. A change due to earlier history requires at least one hit before the start. Thus the [two-wall count inequality](void-bound.md#1-keep-track-of-both-ways-to-disagree) gives

```math
\begin{aligned}
q&=\mathcal R_c(a)+\mathcal R_d(a),\\
-D_c(T)-q&\le p_{\rm cont}-p_{\rm grid}\le D_d(T)+q.
\end{aligned}
```

**Curvature.** We reuse the signed [population derivative allowances](confidence.md#moving-from-a-grid-to-continuous-monitoring). Those bounds weight hidden histories by the Gaussian score and account for the changing score variance as the monitoring start tends to zero. Differentiating the probability inequalities above would be invalid.

For either quantity, add the lower monitoring allowance to the sample mean minus its sampling radius and the upper allowance to the mean plus its radius. Intersect the probability interval with $[0,1]$. For a strictly positive denominator interval the minimum and maximum of the four endpoint quotients enclose every possible ratio. If zero remains possible, the implementation returns an unbounded interval.

The coverage calculation excludes floating-point and pseudorandom generator error. It concerns the stated barriers and one-position Gaussian process with $P(k)\propto k^{-2}$. It does not account for uncertainty in the physical model or predict a catalogue response in observed radius bins.
