# The cloud veto can change the sign of quadratic void bias

[Equations](equations.md#5-which-boundary-wins) · [Monitoring error](void-bound.md) · [Void selection](void-selection.md) · [Batch data](../results/exits) · [Replay](reproduce.md#two-barrier-runs)

We measure how the collapse of a larger region changes the bias of void candidates inside it. A path qualifies at its **first lower crossing** only if every earlier observation, including the immediately preceding one, lies below the collapse threshold. A [second downcrossing after a return to the mean](#separated-return) defines a separate experiment.

**Main result.** For a real-space top hat, changing the upper veto from collapse to turnaround reverses the sign of the cumulative second response through variance 20. The Brownian control obeys a positivity identity for any finite horizon. This comparison concerns one position in a Gaussian initial field. All quantities below are dimensionless.

![Sharp-k and top-hat downcrossings and their densities with and without an upper veto](../results/voids.png)

[Figure 4 and caption](figures.md#4-first-downcrossing) · [Vector PDF](../results/voids.pdf)

## Which histories count?

Let $S=\sigma^2$ grow as the smoothing radius decreases. The first hit selects the largest qualifying scale at this position. Write $d>0$ for the depth of the lower barrier and $c>0$ for the upper one. For a uniform density perturbation $\Delta$, define

```math
\begin{aligned}
\tau_-&=\inf\{S:\delta(S)+\Delta\le -d\},\\
\tau_+&=\inf\{S:\delta(S)+\Delta\ge c\},\\
p_-(T,\Delta)&=\Pr(\tau_-\le T,\ \tau_-<\tau_+),\\
b_n^{\rm L}(\le T)&=\frac{\partial_\Delta^n p_-(T,0)}{p_-(T,0)}.
\end{aligned}
```

The denominator includes the effect of the cloud veto. For the one-wall probability $p_1(T)$ omit the condition on $\tau_+$. The veto removes a fraction $1-p_-/p_1$ of all lower candidates. We never divide the histogram by the number of survivors or by the number of hits in the displayed range.

We set $d=2.81$ to match [Sheth & van de Weygaert](https://arxiv.org/pdf/astro-ph/0311260). [Jennings, Li & Hu, Appendix A](https://arxiv.org/pdf/1304.6087#page=15) corrected the spherical shell-crossing value to about 2.717 for the Einstein–de Sitter model. The calculation below tests both. The upper choices $c=1.686$ and $1.06$ represent collapse and turnaround. A smaller upper threshold rejects more histories.

## What changed at variance 20?

| Walk and thresholds | Accepted probability | Linear response | Quadratic response |
|---|---:|---:|---:|
| Brownian, no upper veto | 0.52978 | −0.27644 | +0.03884 |
| Brownian, collapse | 0.37054 | −0.59677 | +0.00587 |
| Brownian, turnaround | 0.27324 | −0.94399 | +0.00160 |
| Top hat, no upper veto | 0.34318 ± 0.00022 | −0.33997 ± 0.00053 | +0.09788 ± 0.00170 |
| Top hat, collapse | 0.31743 ± 0.00021 | −0.44167 ± 0.00063 | +0.03580 ± 0.00213 |
| Top hat, turnaround | 0.28194 ± 0.00020 | −0.61377 ± 0.00070 | −0.09441 ± 0.00249 |
| Top hat, collapse with $d=2.717$ | 0.32719 ± 0.00021 | −0.44107 ± 0.00064 | +0.03555 ± 0.00203 |

Brownian entries are continuum calculations. Top-hat entries are monitored estimates over 128 independent batches of 32,768 residual walks each. Errors are one Monte Carlo standard error. The rows use $d=2.81$ except where indicated. [All bins and paired differences](../results/exits/responses.csv) include an earlier-start comparison.

- **Changing the filter.** The collapse veto removes **30.06%** of the Brownian lower hits and **7.503 ± 0.019%** of the correlated ones. This reproduces the direction of [Paranjape, Lam & Sheth’s comparison](https://arxiv.org/pdf/1106.2041#page=5) for our spectrum and horizon.
- **Changing the upper threshold.** Moving to turnaround reduces the correlated accepted fraction by **11.18 ± 0.02%** relative to collapse. The paired change in $b_2^{\rm L}$ is **−0.13021 ± 0.00230**. Negative curvature means that the average of the abundances for opposite small shifts falls below the unperturbed value. The linear response remains negative in both rows.
- **Changing the lower threshold.** At fixed collapse threshold, $d=2.717$ increases the accepted probability by **3.075 ± 0.005%** relative to $d=2.81$. The paired quadratic change is **−0.00025 ± 0.00084**. These runs do not resolve a corresponding shift in curvature.

![Cumulative veto loss and both response orders through variance 20, comparing two upper thresholds and no veto](../results/void-response.png)

[Figure 5 and caption](figures.md#5-cumulative-bias) · [Vector PDF](../results/void-response.pdf)

## Which paths carry the curvature?

At any fixed shift, every history that passes the stricter turnaround veto also passes the collapse veto. Let $p_X$ count the histories accepted under collapse but rejected under turnaround. Subtract the two sets of batch weights **before** computing the ratio and its error. This gives the [response of the rejected population](void-selection.md#small-differences-in-counts-can-hide-differences-in-bias).

```math
\begin{aligned}
p_{\rm col}&=p_{\rm turn}+p_X,\\
p_{\rm col} b_{2,\rm col}
 &=p_{\rm turn} b_{2,\rm turn}+p_X b_{2,X}.
\end{aligned}
```

The additional veto removes $0.03549\pm0.00007$ of all top-hat paths. This subset has $b_{2,X}=1.070\pm0.021$. Its contribution to the **unnormalized** curvature is $+0.03798\pm0.00068$, enough to outweigh the negative contribution of the remaining paths. This identity partitions the curvature between disjoint sets of histories at the same horizon. It does not identify a physical mechanism for void formation. In the Brownian calculation the corresponding subset is larger (0.09730 of all paths), yet its unnormalized contribution is only +0.00174. The table records this decomposition for the full horizon only.

## Why Brownian curvature is positive

Under a uniform shift the distances become $d+\Delta$ and $c-\Delta$. The total width $L=d+c$ is fixed. For Brownian motion the lower first-exit flux $f_-(S;x,L)$ obeys the backward heat equation in the starting distance $x$. The [two series for this flux](equations.md#5-which-boundary-wins) provide independent numerical representations.

```math
\begin{aligned}
\partial_\Delta^2 p_-(T,0)
 &=\int_0^T \partial_x^2 f_-(S;d,L) dS\\
 &=2\int_0^T \partial_S f_-(S;d,L) dS\\
 &=2 f_-(T;d,L)>0 .
\end{aligned}
```

A negative **cumulative** curvature is impossible here for a Brownian walk with constant walls at any finite $T>0$. For an ordinary bin $(l,h]$ the result is twice the *difference* between two fluxes, which may be negative. A top-hat walk also carries a slope. The height alone no longer satisfies this diffusion equation. This diagnostic relies on the specified barriers and shift convention. The [extended top-hat scan](diagnostics.md) estimates zero crossings near $T=12$ for turnaround and $T=28$ for collapse. Both estimates are negative at 40. These locations depend on monitoring and interpolation. The joint intervals cover only the two void targets at 20 and the specified halo bin. A negative response in an observed void catalogue would have many other possible causes.

## Integrating the two exits

The [two-state construction](method.md) gives $\delta_i=A+x_i$ with $A$ Gaussian of variance $V=5a/6$, independent of the full residual history from the first monitored node $a$. At each step keep two ordered cutoffs for $A$. Start with $l=-\infty$, $h=+\infty$ and update them in order,

```math
\begin{aligned}
l' &=\max\{l,\min(-d-x_i,h)\},\\
h' &=\min\{h,\max(c-x_i,l')\}.
\end{aligned}
```

The remaining open interval contains precisely the intercepts that have hit neither wall. When it empties the cutoffs freeze. The lower tail has exited below first and the upper tail above first, up to endpoints of zero Gaussian measure. Tracking two independent running extrema without clipping would double count some histories. The sampled comparator checks the barrier order directly, including equality at a node.

Set $z=l/\sqrt V$. At any positive reporting edge the lower tail has conditional probability $\Phi((l-\Delta)/\sqrt V)$. Its weight and derivatives at zero are

```math
\begin{aligned}
w_- &= \Phi(z),\\
w_-' &= -\phi(z)/\sqrt V,\\
w_-'' &= -z\phi(z)/V .
\end{aligned}
```

Thus curvature measures a signed, Gaussian-weighted balance of where the lower cutoff ends up. Changing $c$ clips this cutoff at different points on paths with earlier high excursions. Difference the three cumulative weights per path before averaging and taking ratios. Switching to the complementary normal tail in a positive-tail interval preserves small probabilities even when direct subtraction would round to zero. For the first bin the left endpoint is zero and any anchor hit is included. [Code](../excursion_bias/exits.py) and [direct quadrature tests](../tests/test_exits.py) implement this calculation.

## Reliability checks

The main 637-node grid starts at 0.0625. Keeping every fourth node changes the collapse quadratic estimate by $+0.000077\pm0.000036$. A fresh 693-node run beginning at 0.03125 gives $+0.03679\pm0.00663$ for collapse and $-0.09082\pm0.00794$ for turnaround. A multiresolution comparison alone cannot bound the error of a derivative.

After inspecting the scan, we fixed $T=20$ and ran a separate **2,097,152-walk confirmation** on 6,401 nodes. The [two-barrier error calculation](void-bound.md) bounds missing history before the first node and missed crossings between observations. It reports both signs with a separate allowance for three estimated Monte Carlo standard errors. The calculation applies to these two cumulative responses only. A [finite-sample alternative](confidence.md) supplies a joint check across both void choices and the halo bin.

The [Brownian bridge sampler](../excursion_bias/bridges.py) simulates each bin with four substeps and exact one-sided bridge probabilities. A shared uniform couples the flags. A substep covering two successive barriers can introduce a discrepancy. The documented bound on the joint law of all four outputs is below $1.7\times10^{-26}$ per path in exact arithmetic at the published settings. This mathematical bound excludes the finite resolution of the uniform generator and floating-point arithmetic. The Brownian sample has **775,790** accepted voids among **2,097,152** draws, giving 0.36993 against the exact 0.37054. The infinite-horizon lower fraction is $c/L=0.375$.

We also checked the **timing distribution**, since agreement in total hits could conceal wrong bins. For each Brownian channel the [regression test](../tests/test_void_results.py) includes one category for paths without a qualifying event by 20. It uses edges 0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 16 and 20, pooling the first four intervals for the rare repeat event. Every expected count exceeds 20. With no fitted parameters the Pearson statistics are 12.97, 5.48 and 7.50 on 11 degrees of freedom for upper, lower and lower-first hits, and 2.32 on 8 degrees of freedom for repeats. The four diagnostics share paths.

## Separated return

![A smooth path hits the lower wall, returns to zero, then hits again. The histograms show a much rarer completion for correlated walks.](../results/repeats.png)

[Figure 6 and caption](figures.md#6-separated-return) · [Vector PDF](../results/repeats.pdf)

A literal second touch of a Brownian barrier lacks a positive waiting time. We define a new diagnostic by requiring **a hit of −2.81, a return to zero, then a new hit of −2.81**, ignoring the upper barrier throughout. This reset is an explicit modeling choice. It differs from a later halo crossing inside a void, studied for example by [Parkavousi et al.](https://arxiv.org/pdf/2205.09028#page=3).

For Brownian motion, the strong Markov property gives three independent first passages over distance $d$. Multiplying their Laplace transforms gives

```math
\mathbb E[e^{-\lambda\tau_{\rm rep}}]
 = e^{-3d\sqrt{2\lambda}},
\qquad
\Pr(\tau_{\rm rep}\le T)=2\Phi(-3d/\sqrt T).
```

At $T=20$ the prediction is 0.059429. Simulation gives **124,229 / 2,097,152 = 0.059237**. The smooth monitored walk gives **654 / 4,194,304 = 0.000156 ± 0.000006**, with **188 / 1,048,576** in the earlier-start sample. These are fractions of all walks. The error is binomial. This repeat statistic uses sampled paths and has no continuous-monitoring error bound here.

The experiment measures first-exit probabilities at random Lagrangian positions. Predicting void radii or Eulerian centre bias would also require a cosmological spectrum, volume mapping, tracer selection and a void finder. We compare these requirements with [survey and simulation measurements](void-selection.md#survey-and-simulation-comparisons).
