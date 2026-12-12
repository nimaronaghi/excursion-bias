# First passage with correlated steps

**How much mass can a finite grid miss?** An ensemble of a billion trajectories can measure the wrong probability very precisely. Sampling more walks reduces noise. A finer grid also detects some walks that went above the barrier and returned between observations. These effects can be separated analytically for two useful scale-free models.

This chapter reviews the physics and numerical methods, then derives a monitoring-error bound and its dependence on grid spacing. The bound can be evaluated before drawing a trajectory. It constrains an unconditional first-hit probability. Propagation to a finite-scale correlation requires an extra argument, and differentiation of the bound is generally invalid.

[Problem](#the-event-being-counted) · [Exact controls](#exact-controls) · [Approximations](#where-the-first-crossing-approximations-differ) · [Simulation](#sampling-the-process) · [Grid bound](#a-bound-on-missed-crossings) · [Convergence](#why-the-windows-converge-at-different-rates) · [Physical limits](#what-a-first-passage-benchmark-can-establish)

## The event being counted

At a randomly selected Lagrangian position, smooth the initial linear density contrast over progressively smaller radii $R$. Let $P(k)$ denote the isotropic power spectrum and $W(kR)$ the Fourier-space window. The Gaussian process is fixed by its mean, taken as zero, and covariance

```math
C(R,R')=\int_0^\infty \frac{k^2 dk}{2\pi^2} P(k) W(kR) W(kR'),\qquad S(R)=C(R,R).
```

When $S$ increases as $R$ decreases, use $S$ as the time coordinate and write $C(s,t)$ in variance units. For a barrier $B(S)$, define the first hit $\tau$, cumulative distribution $F$ and density $f$ by

```math
\tau=\inf\{S>0:\delta(S)\ge B(S)\},\qquad F(S)=\Pr(\tau\le S),\qquad f(S)=F'(S).
```

Take $\tau=\infty$ if the set is empty. Over a finite run, a trajectory with no observed crossing belongs in the denominator. For an interval $(a,b]$, the first-hit probability is $F(b)-F(a)$. For constant $B>0$ we use $\nu=B/\sqrt S$. The positive mass fraction per unit $\ln\nu$ is $2Sf(S)$ after reversing orientation. Some papers use $\nu$ for $B^2/S$, including figure 2 of [Nikakhtar et al. (2018)](https://arxiv.org/pdf/1802.04207#page=4). A factor of two in a plot may therefore reflect a change of variable.

[Press & Schechter (1974)](https://articles.adsabs.harvard.edu/pdf/1974ApJ...187..425P) related the mass fraction to the one-scale overdensity tail. The cloud-in-cloud issue appears whenever a trajectory lies below the threshold at the scale of interest but has already exceeded it on a larger smoothing scale. [Peacock & Heavens (1990)](https://adsabs.harvard.edu/pdf/1990MNRAS.243..133P) treated the influence of correlations between scales. [Bond, Cole, Efstathiou & Kaiser (1991)](https://articles.adsabs.harvard.edu/pdf/1991ApJ...379..440B) formulated the first-crossing problem and solved the sharp Fourier cutoff case. [Zentner (2007)](https://arxiv.org/abs/astro-ph/0611454) gives a useful account of the assumptions needed to go from the path to a halo population.

The distinction is consequential in conditional calculations. [Bower (1991)](https://academic.oup.com/mnras/article/248/2/332/1030569) and [Lacey & Cole (1993)](https://adsabs.harvard.edu/pdf/1993MNRAS.262..627L) developed conditional mass distributions and their use in merger histories. Conditioning on a value at a prescribed scale, conditioning on survival to that scale and conditioning on a first hit there select different ensembles. For a process with memory, even fixing the current height need not erase information carried by its earlier slopes.

## Exact controls

For a scale-free spectrum $P(k)=A k^{-2}$ with $A>0$, each of the three windows below gives $S\propto R^{-1}$ with a window-dependent coefficient. In the covariance expressions let $m=\min(s,t)$, $M=\max(s,t)$ and $r=m/M$. The last column is the large-scale regression factor $\lim_{r\to0} C(s,t)/m$.

| Window | $W(x)$ with $x=kR$ | $C(s,t)$ | Limit |
| --- | --- | --- | --- |
| Sharp Fourier cutoff | $\mathbf{1}_{x<1}$ | $m$ | $1$ |
| Real-space spherical top-hat | $3(\sin x-x\cos x)/x^3$ | $m(5-r^2)/4$ | $5/4$ |
| Gaussian | $\exp(-x^2/2)$ | $m\sqrt{2/(1+r^2)}$ | $\sqrt{2}$ |

The top-hat and Gaussian results follow from [Musso & Sheth (2014), §3.2, equation 48 and subsequent discussion](https://arxiv.org/pdf/1401.8177#page=7). Equal variance does not imply equal smoothing mass. The table compares processes at fixed $S$. In a Gaussian field the regression factor multiplies the imposed long-scale overdensity in the conditional mean. Changing the long-scale height can therefore induce a different response from adding a constant to the full path.

### Brownian and completely correlated limits

A sharp Fourier cutoff admits independent shells of the initial Gaussian field. In variance time this yields Brownian motion. For a constant barrier, reflection at the first hit gives

```math
F_{\rm sharp}(S)=2Q(\nu),\qquad
f_{\rm sharp}(S)=\frac{B}{\sqrt{2\pi}S^{3/2}}e^{-B^2/(2S)}.
```

Here $\phi$ and $\Phi$ denote the standard normal density and CDF, and $Q=1-\Phi$. A uniform background $\Delta$ replaces $B$ by $B-\Delta$. The corresponding linear Lagrangian response in a differential bin is $(\nu^2-1)/B$. In a finite bin the exact response is

```math
\frac{2\phi(B/\sqrt b)/\sqrt b-2\phi(B/\sqrt a)/\sqrt a}
{F_{\rm sharp}(b)-F_{\rm sharp}(a)}.
```

Take the lower-endpoint contribution to be zero at $a=0$. This is a continuum check. A grid of Brownian endpoints misses excursions, so direct endpoint counting with a coarse mesh should fail an exact continuum test.

At the opposite extreme take $\delta(S)=Z\sqrt S$ with one standard normal $Z$ for the entire path. Here $F_{\rm one}(S)=Q(\nu)$, exactly half the Brownian result. Half the trajectories never hit any positive constant barrier, even as $S$ tends to infinity. [Paranjape, Lam & Sheth (2012), §§2–3](https://arxiv.org/abs/1105.1990) use this limit to interpret smooth walks and the Peacock–Heavens prescription. Multiplying all bin probabilities by the same constant cancels in the logarithmic response. A correct response alone is consequently a weak validation of the abundance code.

### A comparison that needs no fitted parameters

For this spectrum the covariances increase entrywise from sharp cutoff to top-hat to Gaussian to the rank-one process. The middle inequality follows from

```math
\frac{C_{\rm G}^2-C_{\rm TH}^2}{m^2}
=\frac{(1-r^2)^2(7-r^2)}{16(1+r^2)}\ge0.
```

The diagonals agree. The [Gaussian comparison principle of Slepian (1962)](https://doi.org/10.1002/j.1538-7305.1962.tb02419.x) orders the probability of staying below a common level. One finite-dimensional proof standardizes each component and interpolates the correlation matrices. By [Plackett's normal-integral identity (1954)](https://academic.oup.com/biomet/article-abstract/41/3-4/351/230622), the derivative of the joint lower-tail probability with respect to each pairwise correlation is a nonnegative boundary density integrated over the remaining constraints. The singular limit follows by continuity. Thus, on a common grid ending at $S$,

```math
Q(\nu)=F_{\rm one}\le F_{\rm G,grid}\le F_{\rm TH,grid}
\le F_{\rm sharp,grid}\le 2Q(\nu).
```

Continuous sample paths give the corresponding continuum ordering on taking nested dense grids. This is a check on cumulative probabilities in expectation. The order need not survive taking differences across adjacent bins, differentiating with respect to $B$ or comparing two finite Monte Carlo samples.

## Where the first-crossing approximations differ

### Moving barriers and memory

For Brownian motion and $B(S)=a+\beta S$ with $a>0$, the first-hit density is $a\exp[-(a+\beta S)^2/(2S)]/\sqrt{2\pi S^3}$. A rising linear barrier may never be hit. [Sheth (1998), §3](https://arxiv.org/abs/astro-ph/9805319) develops the linear-barrier model. [Sheth & Tormen (2002)](https://arxiv.org/abs/astro-ph/0105113) use a scale-dependent barrier motivated by ellipsoidal collapse. For general deterministic barriers [Zhang & Hui (2006)](https://arxiv.org/abs/astro-ph/0508384) turn probability conservation into a Volterra integral equation. [Benson et al. (2013)](https://arxiv.org/abs/1209.3018) develop a numerical implementation for non-cold dark matter. [Power & Balu (2026, preprint)](https://arxiv.org/abs/2611.01580) carry this approach into the `foraois` merger-tree package and explicitly flag the Markov approximation for a real-space top-hat.

The key identity behind many integral methods, also related to [Jedamzik (1995)](https://arxiv.org/abs/astro-ph/9408080), is

```math
\Pr[\delta(S)\ge B(S)]
=\int_0^S f(t)\Pr[\delta(S)\ge B(S)\mid \tau=t] dt.
```

For a continuous Markov process the future after a first hit can be generated from the state at that hit. In a correlated walk the kernel on the right still remembers the approach to the boundary. Replacing the condition $\tau=t$ by $\delta(t)=B(t)$ discards that information. [Nagashima (2001)](https://arxiv.org/abs/astro-ph/0108480) additionally separates smoothing, selecting peaks and averaging over finite halo volumes. Effects from these choices can partially cancel in a mass function.

[Maggiore & Riotto (2010, paper I)](https://arxiv.org/abs/0903.1249) impose survival across a discretized path and expand around the covariance $\min(s,t)$. The formulation is useful for tracking memory terms, but truncation accuracy depends on the covariance departure. For instance, a common surrogate correction $\kappa m(1-r)$ would require $\kappa=(1+r)/4$ to reproduce the exact top-hat kernel here. One constant cannot match every scale ratio. [Farahi & Benson (2013)](https://arxiv.org/abs/1303.0337) connect this expansion to integral-equation methods and test the Gaussian filter. Their accuracy depends on mass and barrier shape. [De Simone, Maggiore & Riotto (2011)](https://arxiv.org/abs/1102.0046) extend the conditional treatment to general barriers and non-Gaussian initial conditions.

The stochastic barrier in [Maggiore & Riotto (2010, paper II)](https://arxiv.org/abs/0903.1250) and the drifting, diffusing barrier of [Corasaniti & Achitouv (2011)](https://arxiv.org/abs/1107.1251) introduce another source of scatter. Even independent Brownian noise in the barrier changes the law of the density minus the barrier. Changing that scatter to fit abundance can hide an error in the window covariance.

### Crossing rates and return excursions

For a differentiable walk write $v=d\delta/dS$. The expected number of upward crossings per unit variance is the Rice flux

```math
n_+(S)=p_{\delta(S)}(B(S)) \mathbb E[(v-B'(S))_{+}\mid\delta(S)=B(S)],
```

where $z_+=\max(z,0)$. This counts each upward transition, including later returns by the same path. The [Musso & Sheth (2012)](https://arxiv.org/abs/1201.3876) approximation $f\simeq n_+$ is most useful for rare crossings with little time for a return. The difference from the first-hit density increases when repeated crossings are common.

For constant $B$, differentiating the covariance at equal scales yields ${\rm Cov}(\delta,v)=1/2$. Define $\gamma^2=[4S{\rm Var}(v)]^{-1}$ and $\Gamma=\gamma/\sqrt{1-\gamma^2}$. The top-hat gives $\gamma^2=1/6$ and $\Gamma=1/\sqrt5$. The Gaussian gives $\gamma^2=1/3$ and $\Gamma=1/\sqrt2$. Conditional on $\delta=B$, the slope is normal with mean $B/(2S)$ and standard deviation $1/(2\Gamma\sqrt S)$. Direct integration gives

```math
2S n_+(S)=\phi(\nu)\left[\nu\Phi(\Gamma\nu)+\frac{\phi(\Gamma\nu)}{\Gamma}\right].
```

As $\nu$ approaches zero the right side tends to a positive constant. The total expected count therefore diverges logarithmically at large $S$. Treating this count as a probability everywhere violates normalization.

| Method | Information retained | Important limitation |
| --- | --- | --- |
| [Musso & Sheth (2014), back-substitution](https://arxiv.org/abs/1306.0551) | Conditions the integral kernel on an upcrossing and weights by slope. | A local upcrossing does not enforce the full prior survival history. |
| [Musso & Sheth (2014), multiple crossings](https://arxiv.org/abs/1305.0724) | Adds earlier crossing constraints through a hierarchy that also applies to non-Gaussian fields. | Higher orders require higher-dimensional joint statistics. |
| [Verechtchaguina, Sokolov & Schimansky-Geier (2006)](https://arxiv.org/abs/cond-mat/0506811) and [Nikakhtar et al. (2018), §§3–4](https://arxiv.org/abs/1802.04207) | The Hertz approximation treats crossings as independent with survival $\exp[-\int_0^S n_+(s) ds]$. The Stratonovich approximation incorporates pair correlations in a closure for higher orders. | A positive survival function is insufficient evidence for the accuracy of a barrier derivative. |
| [Noorikuhani & Baghram (2026, preprint), pp. 8–10](https://arxiv.org/pdf/2611.24632#page=9) | Compares Hertz and Stratonovich multiplicities and bias with interpolated Cholesky trajectories for several filters and barriers in a ΛCDM example. | The authors report $2\times10^9$ trajectories and describe the difficulty of differentiating noisy multiplicities. This is a different spectrum from the exact scale-free tests below. |

For wider context, [Lindgren (2019)](https://doi.org/10.1214/18-STS662) compares crossing series and Gaussian-integral methods. A useful distinction for computational work is that the first Rice moment is exact for an expected count even when it is a poor approximation to a probability. The grid test below uses it only as a count.

## Sampling the process

For $n$ nodes and a specified Gaussian covariance, there are several independent ways to generate the finite-dimensional distribution.

* **Covariance factorization.** A lower-triangular square root $L$ with $LL^\mathsf T=C$ maps independent standard normals to a trajectory. [Nikakhtar et al. (2018), §2 and appendix A](https://academic.oup.com/mnras/article/478/4/5296/5025661) explain how Cholesky factors encode the conditional Gaussian law. [Delos (2024), equations 4–5](https://arxiv.org/pdf/2311.17986#page=2) uses an eigenbasis. A dense factor typically costs $O(n^3)$ to compute and $O(n^2)$ per subsequent draw. Adding a diagonal regularizer changes the walk by injecting independent noise at each node. The added variance may look small compared with $S$ while exceeding the variance of a smooth increment.
* **An augmented state.** For a top-hat with $P(k)\propto k^{-2}$, the slope is Markov even though the height alone is not. [Musso & Sheth (2014), §§3.2–3.5](https://arxiv.org/abs/1401.8177) show why this is special. To see the factorization directly, for $s<t$, differentiating $C_{\rm TH}$ twice gives $\mathbb E[v(s)v(t)]=3s^2/(2t^3)$. Thus $S^3v(S)$ has the covariance of Brownian motion run at time $3S^5/2$. A sampler can update the velocity and its integrated contribution to the height jointly in linear time. Matching only the local slope variance for another spectrum generally changes the full covariance. A related kernel-integral approach is given by [Hiotelis & Del Popolo (2017)](https://www.aanda.org/articles/aa/pdf/2017/11/aa31467-17.pdf).
* **Stationarity on logarithmic scales.** Put $u=\ln S$ and $X(u)=e^{-u/2}\delta(e^u)$. At lag $h\ge0$ the top-hat correlation is $(5e^{-h/2}-e^{-5h/2})/4$ and the Gaussian correlation is $\sqrt{{\rm sech}h}$. The latter is also the normalized diffusion covariance of [Majumdar et al. (1996)](https://arxiv.org/abs/cond-mat/9605084) in one dimension with a rescaled clock. Their zero-level persistence exponent cannot be substituted for a finite-time crossing probability at the moving standardized threshold $B e^{-u/2}$. A uniform log grid permits fast Fourier sampling by [circulant embedding](https://doi.org/10.1137/S1064827592240555) when the embedding has nonnegative spectrum. Padding and checking the embedding spectrum matter. Clipping significant negative eigenvalues changes the target law.

### Reducing noise without changing the grid

Suppose the walk has a decomposition $\delta_i=a_i Z+\epsilon_i$ with $Z$ standard normal, independent of the residual vector, and $a_i>0$. For instance, let $Z=\delta(S_0)/\sqrt{S_0}$ and $a_i=C(S_i,S_0)/\sqrt{S_0}$. Conditional on the residuals, survival through node $j$ is the one-dimensional inequality

```math
Z<q_j,\qquad q_j=\min_{i\le j}\frac{B-\epsilon_i}{a_i}.
```

The conditional survival probability is $\Phi(q_j)$ and the corresponding unnormalized first moment of $Z$ is $-\phi(q_j)$. Taking differences between two endpoints integrates out the common mode exactly for the grid event. This is related to [Achtsis, Cools & Nuyens, §4](https://arxiv.org/pdf/1111.4808#page=6) on conditioning a Gaussian vector under barrier constraints and to [Griewank et al.](https://arxiv.org/abs/1712.00920) on preintegration. Variance reduction for each directly conditioned statistic follows from total variance. A ratio still needs its own uncertainty estimate.

A uniform perturbation replaces each candidate by $(B-\epsilon_i-\Delta)/a_i$. When the minimum is unique, its first derivative is $-1/a_i$ at the active index. On a fixed finite grid the derivative of $\Phi(q_j)$ is bounded by $1/(\sqrt{2\pi}\min_i a_i)$, allowing differentiation through the expectation when ties have probability zero. A second derivative can include terms from switches of the active index. General smoothing claims also require care when monotonicity fails, as [Gilbert, Kuo & Sloan](https://arxiv.org/abs/2112.11621) explain.

The top-hat implementation exploits an important special case. Its integrated Gaussian intercept has the same coefficient at every monitored scale. The minimizing index is then independent of $\Delta$, eliminating this source of switch terms. This intercept and the environmental overdensity serve different purposes. The environmental moment requires a separate projection.

## A bound on missed crossings

[Delos (2024), appendix A](https://arxiv.org/pdf/2311.17986#page=15) finds much faster empirical convergence for smooth windows than for the sharp Fourier cutoff. Figure A1 suggests $\Delta\ln\sigma\lesssim0.01$, with $\sigma=\sqrt S$, in the smooth-window mass-function examples tested. These settings do not automatically control a different observable or an arbitrary spectrum. [Bisewski, Crommelin & Mandjes (2017)](https://arxiv.org/abs/1705.06567) show why the placement of observations matters even for a Brownian maximum.

For Brownian motion with sub-barrier endpoints $x,y$ separated by $dS$, reflection gives the intervening crossing probability $\exp[-2(B-x)(B-y)/dS]$. Smooth windows have a different bridge law and retain information outside that interval. The following argument needs only an adjacent pair distribution and the first Rice moment.

### From counts to a probability inequality

Start at $(0,0)$ and monitor the positive variances $S_1<\cdots<S_j$. Let $N_j$ count **all** continuous upcrossings by $S_j$. Let $K_j$ count adjacent sampled transitions from below to at or above the barrier, including the first step from zero. Every observed transition requires at least one continuous upcrossing in its own interval. A path with an unobserved first hit and no sampled hit contributes at least one to $N_j-K_j$. Thus, almost surely,

```math
0\le \mathbf 1_{\{N_j>0\}}-\mathbf 1_{\{K_j>0\}}\le N_j-K_j.
```

Here the positive constant barrier and smooth Gaussian walks ensure that isolated touches without crossing have probability zero. Away from $S=0$ their joint height and velocity distributions are nonsingular. At $S=0$ the path begins strictly below the barrier. Taking expectations gives the model bound

```math
0\le F(S_j)-F_{\rm grid}(S_j)\le
D_j=\mathbb E[N_j]-\mathbb E[K_j].
```

This bound also counts missed *repeat* upcrossings even if the first crossing was detected. It can be conservative, especially at late times. The distinction is essential. No independence of crossings or of adjacent intervals is assumed.

### A closed form with linear evaluation cost

Let $T(h,a)$ denote Owen's function and $E_1(z)$ the exponential integral,

```math
T(h,a)=\frac{1}{2\pi}\int_0^a
\frac{e^{-h^2(1+t^2)/2}}{1+t^2} dt,
\qquad E_1(z)=\int_z^\infty \frac{e^{-t}}{t} dt.
```

Set $\nu_j=B/\sqrt{S_j}$. Integrate the Rice flux by substituting $x=B/\sqrt S$.

```math
\begin{aligned}
\mathbb E[N_j]
&=\int_{\nu_j}^\infty
\phi(x)\left[\Phi(\Gamma x)+\frac{\phi(\Gamma x)}{\Gamma x}\right]dx\\
&=\frac{Q(\nu_j)}{2}+T(\nu_j,\Gamma)
+\frac{E_1((1+\Gamma^2)\nu_j^2/2)}{4\pi\Gamma}.
\end{aligned}
```

For the first term use $\partial_h T(h,a)=-\phi(h)[\Phi(ah)-1/2]$. For the second, substitute $t=(1+\Gamma^2)x^2/2$.

The first observed transition has probability $p_1=Q(\nu_1)$. For $i>1$ let $h=\nu_{i-1}$, $k=\nu_i$, $\rho=C(S_{i-1},S_i)/\sqrt{S_{i-1}S_i}$ and $d=\sqrt{1-\rho^2}$. Condition on the later standardized height or apply the [bivariate normal identity in Meyer, equations 3.10–3.13](https://arxiv.org/pdf/0912.2816#page=6). Since both thresholds are positive,

```math
\begin{aligned}
p_i
&=\int_k^\infty \phi(y)\Phi\left(\frac{h-\rho y}{d}\right)dy\\
&=\frac{\Phi(h)-\Phi(k)}{2}
+T\left(h,\frac{k/h-\rho}{d}\right)
+T\left(k,\frac{h/k-\rho}{d}\right).
\end{aligned}
```

Then $\mathbb E[K_j]=\sum_{i=1}^j p_i$. Evaluation takes one cumulative sum. The implementation cancels the telescoping Gaussian terms and factors out $1-r$ from the arguments of $T$ before division. This avoids subtracting nearly equal correlations on fine grids. Independent quadrature checks both integrals in the tests. The formula is exact under the model assumptions. Floating-point evaluation has no outward-rounding guarantee and can lose relative precision when the bound is very small.

### What the bound implies for a bias measurement

At bin edges $a<b$ let $D_a,D_b$ denote the two cumulative bounds, with $D_0=0$. Subtracting two cumulative errors gives

```math
-D_a\le p_{\rm cont}-p_{\rm grid}\le D_b.
```

There is also an absolute bound for the **unnormalized** first Hermite moment. For any event $A$ of probability $p$ and a standard normal $Z$, the largest possible $\mathbb E[Z\mathbf 1_A]$ comes from selecting the upper tail of probability $p$. To see this, subtract the same quantile times the two event probabilities. The difference vanishes, and exchanging a lower value for an upper one only increases the moment. The lower tail gives the opposite extreme. Define

```math
\kappa(D)=\phi\left(\Phi^{-1}(\min(D,1/2))\right),\qquad \kappa(0)=0.
```

With $m=\mathbb E[Z\mathbf 1_{\tau\in(a,b]}]$ and the same $Z=\delta(S_0)/\sqrt{S_0}$ for both events,

```math
\lvert m_{\rm cont}-m_{\rm grid}\rvert\le \kappa(D_a)+\kappa(D_b).
```

This follows by applying the tail inequality separately to the two cumulative missed events. For a ratio $m/(\sqrt{S_0}p)$, use interval division only if $p_{\rm grid}-D_a>0$. The bound can be wide in rare bins or for very small $S_0$. Monte Carlo uncertainty remains separate. A bound on the CDF at one barrier height cannot by itself bound a derivative with respect to that height.

## Why the windows converge at different rates

This section develops an asymptotic expansion of the **bound**. It does not assert a matching lower bound for the actual first-hit error.

Use $u=\ln S$ and a uniform step $h$ on a fixed finite interval $[u_0,u_1]$. The initial observation at $S_{\min}=e^{u_0}$ still contributes its own deficit $D_{\rm start}$ from the gap between zero and $S_{\min}$. Define $x=B e^{-u/2}$ at an interval midpoint. Write the stationary correlation at positive lag as

```math
\rho(h)=1-\frac{q}{2}h^2+c_3 h^3+c_4 h^4+O(h^5).
```

| Window | $q$ | $c_3$ | $c_4$ |
| --- | ---: | ---: | ---: |
| Top-hat | $5/4$ | $5/8$ | $-155/384$ |
| Gaussian | $1/2$ | $0$ | $7/96$ |

The even extension of the top-hat correlation contains a term proportional to $\lvert h\rvert^3$. It alters the variance of a finite-difference slope at first order in $h$. For the Gaussian window the leading change is quadratic.

### Derivation on one interval

Let $X_-$ and $X_+$ be the standardized endpoint heights. Their mean $Y=(X_++X_-)/2$ and secant slope $V=(X_+-X_-)/h$ are independent normals with zero mean and variances $(1+\rho)/2$ and $q_h=2(1-\rho)/h^2$. The endpoint thresholds are $xe^{h/4}$ and $xe^{-h/4}$. Set

```math
m_h=x\cosh(h/4),\qquad d_h=2x\sinh(h/4)/h.
```

An observed upcrossing requires $V+d_h>0$. In that case $Y$ must lie in the interval centered at $m_h$ with width $h(V+d_h)$. For $V_q\sim\mathcal N(0,q)$ define the positive-part moments

```math
g_j(d,q)=\mathbb E\left[\max(0,V_q+d)^j\right].
```

Let $p_Y$ be the density of $Y$. Expanding its integral symmetrically gives

```math
p_{\rm step}=h p_Y(m_h)g_1(d_h,q_h)
+\frac{h^3}{24}p_Y''(m_h)g_3(d_h,q_h)+O(h^5).
```

The continuous rate per unit $u$ is $L(u)=\phi(x)g_1(x/2,q)$. Its integral over the same interval is $hL+h^3L''/24+O(h^5)$ with derivatives in $u$. Since $\partial_q g_1(d,q)=\phi(d/\sqrt q)/(2\sqrt q)$, subtracting the two expansions for the top-hat yields the interval deficit

```math
h^2 \frac{c_3}{\sqrt q}\phi(x)\phi\left(\frac{x}{2\sqrt q}\right)+O(h^3).
```

When $c_3=0$ the terms of order $h^2$ vanish. Using $m_h=x+xh^2/32+O(h^4)$, $d_h=x/2+xh^2/192+O(h^4)$ and $g_3=(d^2+2q)g_1+qd \partial_d g_1$, the Gaussian interval deficit becomes

```math
\frac{h^3}{24\sqrt q}\phi(x)\phi\left(\frac{x}{2\sqrt q}\right)
\left[24c_4-q^2+(q+1/4)^2x^2\right]+O(h^4).
```

### Summed error and grid design

Let $\Delta H$ denote $H(B/\sqrt{S_{\max}})-H(B/\sqrt{S_{\min}})$ for a function $H$ of peak height. Summing by the midpoint rule with $du=-2dx/x$ gives

```math
D_{\rm TH}-D_{\rm start,TH}
=h\frac{\sqrt5}{8\pi}\Delta\left[E_1(3x^2/5)\right]+O(h^2),
```

```math
D_{\rm G}-D_{\rm start,G}
=h^2\frac{\sqrt2}{48\pi}\Delta\left[
\frac32 E_1(3x^2/4)+\frac34 e^{-3x^2/4}
\right]+O(h^3).
```

With $N$ log intervals from $0.004$ to $10$ and $B=1.686$, the leading terms are $0.94325/N$ and $1.35604/N^2$ respectively. The next table uses the full count difference, independent of any random draws.

A second use of the expansion is to choose top-hat nodes. Write $w(u)$ for the coefficient of $h^2$ in the top-hat interval deficit. For a local density $n(u)$ of nodes per unit log variance, the leading sum is $\int w(u)/n(u) du$ at fixed $\int n(u) du=N$. Cauchy–Schwarz gives the minimizing density $n(u)\propto\sqrt{w(u)}$. Consequently a candidate grid puts equal increments in $E_1(3 B^2/(10S))$. The optimization targets a leading term of a cumulative bound. It need not be optimal for individual bins, a bias estimate or the exact missed probability. Keep required observation and bin edges even when the candidate grid would omit them.

| Intervals | Top-hat, log $S$ | Top-hat, linear $S$ | Top-hat, weighted | Gaussian, log $S$ |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 0.00719338 | 0.00339482 | 0.00267175 | 8.26806 × 10⁻⁵ |
| 256 | 0.00364027 | 0.00170858 | 0.00134169 | 2.06861 × 10⁻⁵ |
| 512 | 0.00183116 | 0.00085669 | 0.00067216 | 5.17253 × 10⁻⁶ |
| 1,024 | 0.00091835 | 0.00042888 | 0.00033636 | 1.29319 × 10⁻⁶ |

For 512 intervals here the weighted grid lowers the top-hat upper bound by about 63% relative to the log grid. This comparison concerns the ideal unconditioned process with a fixed endpoint. It provides no guarantee of a 63% decrease in the error of a measured bias.

<details>
<summary>Reproduce the grid comparison from the installed package</summary>

```python
import numpy as np
from scipy.optimize import brentq
from scipy.special import exp1

from excursion_bias.certificate import missed_cdf_bound

B = 1.686
lo, hi = 0.004, 10.0


def weight_cdf(s):
    return exp1(0.3 * B**2 / s)


for n in (128, 256, 512, 1024):
    values = np.linspace(weight_cdf(lo), weight_cdf(hi), n + 1)
    weighted = [brentq(lambda s: weight_cdf(s) - y, lo, hi) for y in values]
    log_grid = np.geomspace(lo, hi, n + 1)
    linear = np.linspace(lo, hi, n + 1)
    print(
        n,
        missed_cdf_bound(log_grid, B)[-1],
        missed_cdf_bound(linear, B)[-1],
        missed_cdf_bound(weighted, B)[-1],
        missed_cdf_bound(log_grid, B, window="gaussian")[-1],
    )
```

</details>

## What a first-passage benchmark can establish

[Robertson et al. (2009)](https://arxiv.org/abs/0812.3148) found a tension between barriers inferred from protohalo overdensities and the abundances they implied. [Achitouv et al. (2013)](https://arxiv.org/abs/1212.1166) emphasized the distinction between special and random Lagrangian positions, finding consistency in their low-mass tests. [Delos (2024)](https://academic.oup.com/mnras/article/528/2/1372/7521316) found that a real-space top-hat with a constant threshold near 1.5 gave a good account of certain simulated mass functions, with results sensitive to halo mass definition. The numerical benchmark here fixes 1.686 to isolate the stochastic calculation. It does not fit the threshold.

The difference between aggregate counts and particle-level assignment is especially clear in [Wisłocka et al. (2025)](https://arxiv.org/abs/2503.07735). Their simulations with smoothed initial conditions show roughly 0.4–0.8 dex scatter in final halo mass at a fixed first-accretion smoothing scale. Even excellent first-hit statistics cannot settle that mapping.

Extensions also change which event is relevant. [Sheth & van de Weygaert (2004)](https://arxiv.org/abs/astro-ph/0311260) require competition between two barriers for voids. [Furlanetto, Zaldarriaga & Hernquist (2004)](https://arxiv.org/abs/astro-ph/0403697) relate ionized regions to a scale-dependent ionization criterion. [Lam & Li (2012)](https://arxiv.org/abs/1205.0059) investigate the role of correlated steps for environment-dependent collapse in modified gravity. The [void experiment](voids.md) extends the shared-intercept estimator to the first of two competing exits. A moving or environment-dependent barrier would require a separate analysis.

### Scope and source selection

This is a targeted critical review through 12 December 2026. It follows the literature on first crossings, smoothing kernels, Gaussian comparison, level crossings and numerical monitoring through journal articles and arXiv, including references cited in the foundational papers and recent numerical comparisons. The 2026 preprints are identified separately. The comparison inequalities, count-deficit calculation, asymptotic expansions and example grid are derived here from established results. No priority claim is made. The review does not attempt a census of halo mass function fitting formulas, all merger-tree codes or all physical models of collapse.
