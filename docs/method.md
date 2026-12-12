# Estimating bias without differentiating a histogram

[Overview](../README.md) · [Bias recurrence](notebook.md) · [Results](results.md) · [Error analysis](curvature.md)

## A specific experiment

Follow the linearly extrapolated Gaussian density $\delta(S)$ at one Lagrangian position as the smoothing radius decreases. The variance $S$ increases. Fix a constant barrier $B=1.686$, a real-space spherical top hat and a power spectrum proportional to $k^{-2}$. The amplitude drops out when the clock is $S$. No mass conversion, halo finder or redshift calibration enters this experiment.

Let $p(B)$ be the probability that the first observed hit lies in $(s_l,s_r]$. A uniform density perturbation $\Delta$ replaces $B$ by $B-\Delta$. The Lagrangian responses are defined by

```math
\begin{aligned}
\frac{p(B-\Delta)}{p(B)} &=1+b_1^{\rm L}\Delta+\frac12 b_2^{\rm L}\Delta^2+\cdots,\\
b_1^{\rm L}&=-\frac{p^\prime}{p},\\
b_2^{\rm L}&=\frac{p^{\prime\prime}}{p}.
\end{aligned}
```

Derivatives hold the grid and bin edges fixed. The second log derivative would subtract $(b_1^{\rm L})^2$. A response to an actual change in the cosmological background would require further physics.

## 1. Two variables generate the exact covariance

For $m=\min(s,t)$ and $M=\max(s,t)$, the covariance is $m[5-(m/M)^2]/4$. This special case has a Markov velocity [Musso & Sheth (2014), equation 48](https://arxiv.org/pdf/1401.8177#page=7). The height alone has memory. Here is a convenient construction that exposes the direction of a uniform shift.

With Brownian motion $W$ and $K=\sqrt{15/8}$, define

```math
\begin{aligned}
X(s)&=K W(s),\\
J(s)&=K\int_0^s (u/s)^2 dW(u),\\
\delta(s)&=X(s)-J(s).
\end{aligned}
```

Integrating the product of the two kernels from 0 to $m$ gives $K^2(2m/3-2m^3/(15M^2))$, precisely the target. Increments beyond a given node are independent of its state. Also $\delta'(s)=2J(s)/s$, so this representation includes smooth trajectories despite the Brownian driver.

For a transition $s\to t$, put $r=s/t$, $d=K\sqrt{t-s}$ and draw independent standard normals $g,h$. Use

```math
\begin{aligned}
X_t&=X_s+dg,\\
J_t&=r^2J_s+d(\mu g+\eta h),
\end{aligned}
```

```math
\begin{aligned}
\mu&=(1+r+r^2)/3,\\
\eta&=(1-r)\sqrt{(4r^2+7r+4)/45}.
\end{aligned}
```

These are the mean and standard deviation of the weight $(u/t)^2$ for a uniform integration point $u$ in $[s,t]$. The factored expression for $\eta$ avoids subtracting two numbers near one. [The sampler](../excursion_bias/walks.py) uses exact node transitions. No Euler time discretization or diagonal jitter is required. Crossings between nodes still matter.

## 2. Integrate the part that moves every height equally

At the first monitored node $a>0$ define

```math
A=X(a)-\frac53 J(a)=\delta(a)-\frac23J(a).
```

Direct integration gives ${\rm Var} J(a)=3a/8$, ${\rm Cov}(X(a),J(a))=5a/8$, so $A$ and $J(a)$ are independent Gaussian variables with $v={\rm Var} A=5a/6$. Every future height equals $A$ plus a residual independent of it. Simulate only the residual, starting at $X_{\rm res}(a)=5J(a)/3$. No covariance matrix needs to be inverted.

For the residual running maxima $M_l,M_r$ through the two bin edges, a first hit in the bin requires

```math
B-M_r\le A < B-M_l.
```

This interval can be empty. It enforces the entire monitored history, including an exceedance at $a$. Let $z_i=(B-M_i)/\sqrt v$ and write $\phi,\Phi$ for the standard Gaussian density and CDF. Integrating the interval and differentiating in the uniform shift gives the three per-path quantities

```math
\begin{aligned}
w&=\Phi(z_l)-\Phi(z_r),\\
d_1&=\frac{\phi(z_r)-\phi(z_l)}{\sqrt v},\\
d_2&=\frac{z_r\phi(z_r)-z_l\phi(z_l)}{v}.
\end{aligned}
```

The estimates are $\bar w$ and $\bar d_n/\bar w$. The numerators are unbiased on the specified grid. Ratios have the usual finite-sample bias. Derivatives are bounded for fixed $a>0$. The active maximum cannot switch when all heights move by the same amount. In contrast, integrating an arbitrary correlated coordinate can leave a minimum over unequal slopes, where a naive second derivative misses boundary terms. See the [conditional integration argument](first-passage.md#reducing-noise-without-changing-the-grid).

For the paired comparator we also sample $A$. Multiply the hit indicator by $1$, $A/v$ and $A^2/v^2-1/v$. These are the Gaussian likelihood weights for a uniform mean shift. The formulas above are their conditional expectations given the residual. This is Rao–Blackwellization. It removes the conditional component of variance, including for the influence functions of the ratios. The [measured gain](results.md) refers to this specific sampled comparator, without assuming a runtime advantage over every possible algorithm.

### What the precision ratio depends on

The anchor $a$ sets the intercept variance $v=5a/6$. Bringing it closer to zero protects against missing early history but concentrates the derivative weights. Assume an active residual maximum has a smooth nonzero density near the threshold as the anchor shrinks, and the bin endpoints do not cancel the leading boundary contributions. An $O(\sqrt v)$ fraction of draws then lies in the effective Gaussian strip. The first derivative has scale $v^{-1/2}$ there, the second $v^{-1}$. Squaring, multiplying by strip width and taking a square root suggests these standard-error scales at fixed path count and nonvanishing bin mass.

```math
\begin{aligned}
{\rm SE}_{\rm int}(b_1)&\sim a^{-1/4},&
{\rm SE}_{\rm sampled}(b_1)&\sim a^{-1/2},\\
{\rm SE}_{\rm int}(b_2)&\sim a^{-3/4},&
{\rm SE}_{\rm sampled}(b_2)&\sim a^{-1}.
\end{aligned}
```

These are heuristic powers for ordinary bins. Atoms shared by the two maxima, changing grids and rare-event conditioning can change a finite-range comparison. The sampled likelihood weights carry explicit inverse powers of the intercept standard deviation over the entire hit set.

| Start of monitoring | Independent paths | Median sampled / integrated SE for quadratic bias |
|---:|---:|---:|
| 0.125 | 8,388,608 | 4.18 |
| 0.0625 | 2,097,152 | 4.82 |

Compare $\mathrm{SE}\sqrt{N}$ between runs to remove the path-count dependence. On halving $a$, the median multiplier across bins was **1.77** for the integrated quadratic estimator and **2.01** for its sampled counterpart. The relative advantage rose while both absolute precisions deteriorated. A different score direction, binning or compute budget would require a new benchmark. See the [main](../results/main/summary.csv) and [earlier-start](../results/early/summary.csv) tables.

## 3. Response to a smoothed environment

In this section $u$ denotes the environmental variance and $a$ the start of monitoring. For $0<u\le a$ define $Y=\delta(u)/u$ and $j=J(a)/v_J$ with $v_J=3a/8$. The desired Hermite weights are $Y$ and $Y^2-1/u$. Their Gaussian projections involve

```math
\begin{aligned}
c&={\rm Cov}(Y,A)=5/4-5(u/a)^2/12,\\
e&={\rm Cov}(Y,J(a))=(u/a)^2/4.
\end{aligned}
```

Conditional on $A,J(a)$, the mean of $Y$ is $cA/v+ej$ and its residual variance is $1/u-c^2/v-e^2/v_J$. The residual is independent of future innovations. Integrate out both it and $A$ to obtain environmental numerators

```math
\begin{aligned}
d_1^{\rm H}&=c d_1+e j w,\\
d_2^{\rm H}&=c^2 d_2+2ce j d_1+e^2(j^2-1/v_J)w.
\end{aligned}
```

Averaging and dividing by $\bar w$ gives the two measured coefficients. As $u$ tends to zero with the grid fixed, the factors relative to the uniform responses become $5/4$ and $25/16$. This window dependence follows from [Paranjape & Sheth (2012)](https://arxiv.org/abs/1105.2261) and the [Hermite construction](https://arxiv.org/abs/1205.3401). It is encoded in the covariance, so the projected measurement is not an independent discovery of those factors. We [derive the finite-grid correction](lagrangian-bias.md#4-a-finite-grid-check-specific-to-the-top-hat) when some monitored nodes precede $u$.

## 4. Match the analytical curves to the bins

For any cumulative statistic $F(\nu)$ with $\nu=B/\sqrt S$, define $U=dF/d\ln S$. The bin mass is the right-minus-left difference $[F]$. At fixed edges

```math
\begin{aligned}
-p'(B)&=2[U]/B,\\
p''(B)&=2[U-\nu dU/d\nu]/B^2.
\end{aligned}
```

[The analytical module](../excursion_bias/theory.py) uses these boundary terms for sharp-k Brownian first passage, the mean count of all upward crossings $R$, and the Hertz model $1-\exp(-R)$. For the second statistic, “mass” means expected count. Hertz models upcrossings as independent. The [first-passage calculation](first-passage.md#crossing-rates-and-return-excursions) gives $R$ and the limits of that assumption. All curves use the same bin edges. A pointwise prediction at a bin midpoint can give a different answer near a zero.

## 5. Uncertainty, memory and checks

Each equal-sized batch has an independent PCG64 stream spawned by NumPy's SeedSequence. For batch numerator $D_i$, probability $P_i$, ratio $b=\bar D/\bar P$ and $m$ batches, form $I_i=(D_i-bP_i)/\bar P$. Use the sample standard deviation of $I_i$ divided by $\sqrt m$ for a Monte Carlo standard error. The sample covariance of the stacked influences divided by $m$ gives the full joint covariance. Paired differences use $I_i-I'_i$. Different random seeds are used for the early-start and confirmation runs.

With $n$ nodes, $N$ residual draws, batch size $m_b$, $k$ output edges and $g$ nested meshes, the work is $O(nNg)$ and live array storage is $O(n+m_bkg)$ for fixed output statistics. Batches are written incrementally. Halving the mesh probes monitoring error on common paths. The [curvature calculation](curvature.md) instead bounds a population derivative error in the confirmation bin.

[Deterministic tests](../tests/test_sampler.py) feed basis vectors through the actual transition code and whiten the resulting factor against dense Cholesky. Independent integration of a two-node truncated Gaussian checks both response orders and environmental weights. [Additional tests](../tests/test_theory.py) integrate the Rice rate and perturb the barrier directly.
