# Which halo bias does a correlated walk measure?

For a scale-free spectrum with index $-2$, a real-space top-hat can produce a large-scale environmental coefficient **25% larger in magnitude** than the response to a uniform density shift. The Gaussian window gives a factor of $\sqrt{2}$. These factors arise from the smoothing windows, even with perfectly Gaussian initial conditions. Treating their difference as evidence for a new collapse mechanism would misread the experiment.

We derive the window factors under a first-crossing constraint and [measure both responses](results.md#a-bin-where-the-approximations-disagree) on the same paths. The [conditional estimator](method.md) lets us compare the two definitions without differencing noisy histograms.

## 1. Four measurements that share a name

Write $\delta(s)$ for the linearly extrapolated density contrast at one Lagrangian position, smoothed so its variance is $s$. Let $F$ be the event that the first crossing of a barrier $B$ falls in a fixed bin, with probability $p>0$. Smaller variance corresponds to larger smoothing radius for the spectra considered here. Let $a$ denote an environmental variance and $D=\delta(a)$.

| Measurement | What varies | What the coefficient means |
|---|---|---|
| Uniform response | Add the same $\Delta$ to every monitored height | Fractional change in the bin probability per unit imposed overdensity |
| Conditional slope | Vary the prescribed height $D=d$ at fixed $a$ | Slope at a chosen point of the conditional abundance curve |
| Environmental cross-correlation | Average $D/a$ over first crossings in the bin | Linear regression on a specified smoothed field |
| Large-scale spatial bias | Compare tracer and matter fluctuations across positions | Low-wavenumber limit of a specified cross-spectrum ratio, with coordinates and epoch fixed |

The first three are accessible to one-point trajectory simulations. The last requires a spatial field or a physical argument connecting its long modes to abundance responses. [Schmidt, Jeong & Desjacques (2013)](https://arxiv.org/abs/1212.0868) explain why response coefficients can be independent of an arbitrary coarse-graining scale even when coefficients fitted to a smoothed field vary with that scale. [Desjacques, Jeong & Schmidt (2018), §§3 and 5](https://arxiv.org/abs/1611.09787) place these definitions in the broader expansion for galaxy bias.

### The sharp-k reference

[Kaiser (1984)](https://ntrs.nasa.gov/citations/19850028648) showed how rare regions of a Gaussian field can cluster strongly. [Bond et al. (1991)](https://ntrs.nasa.gov/citations/19910069579) supplied the first-crossing construction that assigns a scale to patches exceeding a threshold on several scales. [Mo & White (1996)](https://arxiv.org/abs/astro-ph/9512127) related the conditional initial abundance to the clustering of evolved haloes. The distinction between a threshold exceedance, a first crossing and a final halo enters before any numerical approximation.

We define the uniform Lagrangian coefficients by

```math
b_n^{\rm L} = \frac{1}{p}
\left.\frac{d^n}{d\Delta^n}\Pr[F(\delta+\Delta)]\right|_{\Delta=0}
= \frac{(-1)^n}{p}\frac{d^n p}{dB^n}
```

for a constant barrier translated rigidly at fixed variance grid and bin edges. At second order this gives $p''/p$. Differentiating $\ln p$ twice instead yields $b_2^{\rm L}-(b_1^{\rm L})^2$.

For Brownian walks monitored continuously from zero, the first-crossing density is $f(s)=B\exp[-B^2/(2s)]/\sqrt{2\pi s^3}$ for $B>0$. Differentiating at fixed $s$ with $\nu=B/\sqrt{s}$ gives

```math
b_1^{\rm L}(s)=\frac{\nu^2-1}{B},
\qquad b_2^{\rm L}(s)=\frac{\nu^4-3\nu^2}{B^2}.
```

For a finite interval $I$ the corresponding answer is $\int_I f b_n^{\rm L} ds/\int_I f ds$. Evaluating at the midpoint can shift a zero crossing, especially for $b_2$. Discrete monitoring adds another error because it can miss crossings between nodes. Under the usual linear conversion for conserved, comoving tracers the Eulerian coefficient is $1+b_1^{\rm L}$. A quadratic Eulerian coefficient requires additional evolution terms.

[Sheth & Tormen (1999)](https://arxiv.org/abs/astro-ph/9901122) demonstrated the usefulness of inferring large-scale bias from a fitted abundance. [Sheth, Mo & Tormen (2001)](https://arxiv.org/abs/astro-ph/9907024) connected an effective moving barrier to ellipsoidal collapse. For a barrier $B(s,\delta_c)$, differentiating the parameter $\delta_c$ changes the barrier by $\partial B/\partial\delta_c$ at each $s$. A uniform environmental shift changes its effective height by the same amount everywhere. A comparison must specify which of these experiments is intended.

## 2. Why conditioning changes a whole path

Let the monitored vector be $X_i=\delta(s_i)$ with covariance $C$, and let $c_i=\langle X_i D\rangle$. For a jointly Gaussian field,

```math
X\mid D=d \sim \mathcal N\left(\frac{c}{a}d,\ C-\frac{cc^\top}{a}\right).
```

This formula holds even when a monitored coordinate equals $D$, in which case the conditional law is singular. The conditional mean follows a profile in variance and the conditional scatter changes. Moreover, $F$ excludes any earlier crossing. Conditioning on $D=d$, requiring survival to $a$, and requiring a first hit at $a$ define three different ensembles. [Musso & Sheth (2014), §§4.1–4.2](https://arxiv.org/pdf/1401.8177) spell out the difference between environment and progenitor calculations. [De Simone, Maggiore & Riotto (2011)](https://arxiv.org/abs/1102.0046) treat generic barriers and two-barrier probabilities, with most of their Gaussian calculations using sharp-k filtering.

There is a useful exact reformulation of environmental measurements. Use probabilists' Hermite polynomials, $H_1(x)=x$ and $H_2(x)=x^2-1$. Then

```math
b_n^{\rm H}(a) = a^{-n/2} \mathbb E[H_n(D/\sqrt a)\mid F].
```

For example, $b_1^{\rm H}=\mathbb E[D\mid F]/a$ and $b_2^{\rm H}=(\mathbb E[D^2\mid F]-a)/a^2$. These are moments of the selected environments. To interpret them, tilt the entire joint Gaussian by $\exp(tD/a-t^2/(2a))$. Completing the square shifts $X$ by $tc/a$ and leaves its covariance unchanged. Thus

```math
\mathbb E[\mathbf 1_F(X)\exp(tD/a-t^2/(2a))]
=\Pr[F(X+t c/a)] .
```

The derivative of order $n$ at zero divided by $p$ gives precisely $b_n^{\rm H}$. **The environmental estimator measures a response in direction $c/a$.** Even for an event with a discontinuous indicator, the derivation differentiates a Gaussian weight. It does not differentiate a sampled crossing index. By contrast, differentiating $\Pr(F\mid D=d)$ at zero retains the reduced conditional covariance. For a nonlinear selection the two operations generally disagree at finite $a$.

This argument connects the Hermite construction of [Musso, Paranjape & Sheth (2012), §§2.3 and 3.5, Appendix B](https://arxiv.org/pdf/1205.3401) to the shifted environment distribution of [Stücker et al. (2025), equations 11–14 and Appendix A](https://arxiv.org/pdf/2405.01950). The latter explicitly discuss the filter-dependent rescaling and the effect of correlated spatial derivatives. In the expressions above the baseline is the unconditioned Gaussian measure, with survival enforced inside $F$. A histogram preselected on survival has a different normalization.

### Window geometry at spectral index $-2$

For $P(k)\propto k^{-2}$, $s(R)\propto R^{-1}$ for each of these filters. With $r=a/s\leq1$ and $\epsilon_\times=2 \partial\ln C(s,a)/\partial\ln s$ at fixed $a$, the profiles for matching environmental and walk filters are

| Window | $C(s,a)/a$ | $\epsilon_\times$ for $s>a$ | Limit of $C(s,a)/a$ as $r\to0$ |
|---|---|---|---|
| Sharp Fourier cutoff | $1$ | $0$ | $1$ |
| Real-space spherical top-hat | $(5-r^2)/4$ | $4r^2/(5-r^2)$ | $5/4$ |
| Gaussian $W(kR)=\exp[-(kR)^2/2]$ | $\sqrt{2/(1+r^2)}$ | $2r^2/(1+r^2)$ | $\sqrt{2}$ |

[Paranjape & Sheth (2012), §§2.2–2.3 and Appendix A](https://arxiv.org/pdf/1105.2261) traced the large-scale factors to the difference between the cross-window integral and the variance integral. Their numerical example uses Gaussian smoothing with index $-1.2$, for which the factor tends to $2^{0.9}$. [Musso & Sheth (2014), equation 48 and the following paragraph](https://arxiv.org/pdf/1401.8177) give the covariances and identify the special Markov property of the top-hat **velocity** at index $-2$.

On a fixed positive grid, sending $a$ below every node and then to zero makes each direction constant. Consequently $b_n^{\rm H}\to A^n b_n^{\rm L}$, with $A$ given by the last column. For the top-hat this makes the quadratic factor $25/16$. This argument takes a fixed-grid limit. An interchange with continuous monitoring down to zero requires control of early crossings.

## 3. Where the analytic approximations differ

**Expanding around independent increments.** [Maggiore & Riotto (2010)](https://arxiv.org/abs/0903.1249) organize the absorbing path probability into a Markov part and memory terms. [Ma et al. (2011)](https://arxiv.org/abs/1007.4201) extend the conditional calculation to bias, with parameters for memory and barrier diffusion. This approach separates two physical effects, though a fitted memory parameter cannot by itself establish the full covariance of a given window. A direct comparison also has to match the environmental normalization.

**Counting positive slopes.** [Musso & Sheth (2012)](https://arxiv.org/abs/1201.3876) approximate first crossings using the joint density of height and slope $v=d\delta/ds$. For a differentiable barrier and sufficiently smooth walks the upcrossing intensity is

```math
f_{\rm up}(s)=\int_{B'(s)}^\infty (v-B'(s)) p_{\delta,v}(B(s),v) dv.
```

This counts every upward crossing. It is especially useful when prior crossings are rare. The Brownian reference lacks a finite ordinary slope. Conditioning the height and slope jointly leads to the widely used two-term linear form

```math
b_1^{\rm H}(a,s)\simeq\frac{C(s,a)}a
\left[b_{10}(s)+\epsilon_\times(a,s)b_{11}(s)\right].
```

[Musso, Paranjape & Sheth (2012), equations 28 and 37–41, figures 2–6](https://arxiv.org/pdf/1205.3401) test conditional crossings and both linear and quadratic bias for Gaussian-filtered $k^{-1.2}$ walks. Their comparisons show departures at large $s$ and for conditioning near the barrier. The slope term has a Fourier interpretation because differentiating a Gaussian window with respect to radius introduces a factor of $k^2$. This mechanism is distinct from the large-scale effect of primordial non-Gaussianity. A first-hit condition can also depend on the trajectory well before the final height and slope.

**Accounting for recrossings.** [Nikakhtar et al. (2018)](https://arxiv.org/abs/1802.04207) compare a Stratonovich approximation to Cholesky-generated trajectories. The Hertz approximation treats upcrossings as independent events. Stratonovich incorporates their pair correlations. Their performance for abundances is relevant to bias because differentiation can magnify small shape errors.

The closest recent comparison is [Noorikuhani & Baghram (November 2026 preprint), §3, equations 68–70 and figures 2–4](https://arxiv.org/html/2611.24632v1). They report two billion Cholesky trajectories, three filters, constant and moving barriers, and better agreement for Stratonovich than Hertz at low peak height. There is an important distinction within the paper. Equations 68–69 separate the window factor and barrier derivative. The numerical comparisons in §3.1 use the universal multiplicity prescription of equation 70 for **linear Eulerian** bias. The authors flag the noise in higher derivatives. A direct quadratic Lagrangian response in fixed bins tests a complementary quantity without requiring a universal mass-function fit.

## 4. A finite-grid check specific to the top-hat

The following algebra combines the covariance and Gaussian response identities above. It makes no assumption about the accuracy of the upcrossing approximation. For a vector $u$, define $\mathcal R(u)=p^{-1}\partial_t\Pr[F(X+tu)]|_{t=0}$. This derivative is linear in $u$ for a nonsingular finite Gaussian vector.

If $a\leq\min_i s_i$, every monitored coordinate has the top-hat profile in the table. Therefore

```math
b_1^{\rm H}(a)=\frac54 b_1^{\rm L}
-\frac{a^2}{4} \mathcal R\left((s_i^{-2})_i\right).
```

The intercept of a line in $a^2$ is $5b_1^{\rm L}/4$ **for any fixed bin**. The quadratic response is a polynomial of degree at most two in $a^2$, by bilinearity of the second derivative. This is a special property of this kernel on this domain. It explains why agreement with a two-term linear fit alone cannot establish that selection depended only on the final height and slope. The [method](method.md) exploits a common Gaussian component of the monitored heights.

<details>
<summary>What changes when monitoring starts before the environmental scale?</summary>

For this same kernel let $Z_a=6\delta(a)/(5a)-2\delta'(a)/5$. Differentiating the covariance with respect to $a$ gives

```math
q_a(s)=\mathbb E[Z_a\delta(s)]=
\begin{cases}
(3s/a-(s/a)^3)/2, & s<a,\\
1, & s\ge a.
\end{cases}
```

Its variance is $6/(5a)$. Gaussian tilting now gives $\mathbb E[Z_a\mid F]=\mathcal R(q_a)$. If the first eligible hit node is at or after $a$, raising a single node with $s_i<a$ can only disqualify a path. The magnitude of its probability derivative is at most the marginal Gaussian density at $B$, obtained by integrating over the remaining coordinates at that boundary. With $\phi$ the standard normal density,

```math
0\leq\mathbb E[Z_a\mid F]-b_1^{\rm L}
\leq \frac{1}{p}\sum_{s_i<a}
\left(1-q_a(s_i)\right)\frac{\phi(B/\sqrt{s_i})}{\sqrt{s_i}}.
```

This bound applies only to the projected variable $Z_a$ on a fixed grid with first hits assigned at nodes. It can be loose for fine grids and rare bins. Crossings missed between samples require a separate convergence test.

</details>

## 5. What survives comparison with simulated haloes?

### The choice of positions and filters

[Bardeen et al. (1986)](https://articles.adsabs.harvard.edu/pdf/1986ApJ...304...15B) count spatial maxima using the field gradient and Hessian. [Paranjape & Sheth (2012), *Peaks theory and the excursion set approach*](https://arxiv.org/abs/1206.3506) combine that spatial selection with an excursion in smoothing scale. [Paranjape, Sheth & Desjacques (2013)](https://arxiv.org/abs/1210.1483) incorporate a mass assignment, a mass-dependent threshold and scatter measured from simulations. These ingredients alter the sample of trajectories that represents a halo population.

[Chan, Sheth & Scoccimarro (2017)](https://arxiv.org/abs/1511.01909) measure an effective protohalo window with rounded edges. Their [companion consistency analysis](https://arxiv.org/abs/1701.01701) shows how nearly degenerate slope and curvature contributions can still yield a good two-parameter description. This makes it risky to infer a unique collapse model from a successful fit to a cross-correlation.

An instructive comparison concerns the collapse threshold. [Delos (2024), §§4.2 and 5.3](https://arxiv.org/pdf/2311.17986) reports successful conditional and unconditional mass-function tests with a real-space top-hat and $B=1.5$ for particular halo definitions and cosmologies. [Salvador-Solé & Manrique (2024)](https://arxiv.org/abs/2408.15918) pursue a different peak-nesting treatment and discuss biases from the halo finder itself. These studies target different observables. A scale-free walk with a prescribed $B$ is a controlled test of the crossing calculation. Choosing the best physical threshold requires the halo definition, spectrum and catalogue selection.

### What different estimators can recover

| Evidence | What it tests | Consequence for a walk experiment |
|---|---|---|
| [Paranjape et al. (2013)](https://arxiv.org/abs/1305.5830) | Scale-dependent real-space measurements in $N$-body simulations and PINOCCHIO | Measure several smoothing scales before interpreting a response. |
| [Castorina, Paranjape & Sheth (2017), equations 16–20 and figures 7–9](https://arxiv.org/pdf/1611.03613) | Reconstruction with different correlated probes, including derivatives | Weak quadratic components are difficult to recover when the probes have similar profiles. Estimate their covariance jointly. |
| [Biagetti et al. (2014)](https://arxiv.org/abs/1310.1401) | Gradient and curvature contributions around protohaloes | Offsets between peaks and halo centres matter. Their analysis leaves tension in one nonlocal coefficient. |
| [Modi, Castorina & Seljak (2017)](https://arxiv.org/abs/1612.01621) | Fourier and real-space estimates of local and anisotropic quadratic terms | A scalar density response probes only one part of quadratic bias. |
| [Li, Hu & Takada (2016)](https://arxiv.org/abs/1511.01454) | Separate-universe abundance matching versus halo–matter cross-correlations | They find agreement at the 1–2% level over a range of average biases, while inferring bias from universality alone can miss by 10% or more. |
| [Lazeyras et al. (2016)](https://arxiv.org/abs/1511.01096) | Linear through cubic responses in curved separate universes | Direct responses agree well with independent linear and quadratic clustering estimates. The assumed mass function affects the accuracy of approximate predictions. |

A separate-universe calculation includes the altered growth and expansion of a region. Translating a fixed walk barrier holds the walk covariance and dynamics fixed. The latter isolates a precisely defined piece of the physical problem.

### Selection beyond the density height

[Sheth, Chan & Scoccimarro (2013)](https://arxiv.org/abs/1207.7117) use a shear-dependent model to expose nonlocal Lagrangian contributions. [Castorina & Sheth (2013)](https://arxiv.org/abs/1301.5128) show that even two walks with independent increments can exhibit assembly effects when the selection depends on another variable. [Zhang, Ma & Riotto (2014)](https://arxiv.org/abs/1312.0358) obtain environmental dependence of progenitors via non-Markovian multiple crossings. These provide different routes to correlations with assembly history. A single mass-bin response cannot discriminate between them.

[Lazeyras, Musso & Schmidt (2017)](https://arxiv.org/abs/1612.04360) measure responses after splitting simulated haloes by concentration, spin, mass accretion rate and ellipticity. More recent work asks how much information remains in the whole distribution of environments. In their companion paper [*Gaussian Lagrangian Galaxy Bias*](https://arxiv.org/abs/2405.01951), Stücker et al. test a positive Gaussian form for the Lagrangian selection function. [Banerjee (2026)](https://arxiv.org/abs/2604.00097) interprets population averages through selection from jointly Gaussian bias fields. Both suggest examining conditional scatter as well as the mean. Even for Gaussian input walks, a constraint excluding prior hits can strongly distort the selected distribution.

## 6. Experiments that would distinguish the explanations

1. **Separate history from geometry.** Use one ensemble to compare the top-hat intercept above with a direct response. Move the environmental variance past the first monitored node, keeping bin edges fixed. Test the one-sided bound with paired uncertainties.
2. **Separate recrossings from derivative noise.** At fixed barrier and filter, compare first-hit and all-upcrossing responses on identical paths. Compare bin-integrated Hertz and Stratonovich derivatives to those same bins. Repeat at finer resolution before attributing a discrepancy to the approximation.
3. **Separate window choice from halo selection.** At common peak height, replace the exact top-hat covariance by the Gaussian covariance, then by a measured protohalo filter. Introduce peak or shear selection as a separate change. Only the last steps require a spatial or multivariate model.
4. **Test physical calibration.** For a specified cosmology, halo finder, epoch and mass definition, compare a blind prediction with a separate-universe response and a low-wavenumber cross-spectrum. Report the Lagrangian-to-Eulerian mapping and retain cross-bin covariance.

### What the present calculation resolves

For $1<S\le1.5$ the main run gives a [linear response](results.md) of 0.94359 to a uniform shift and a Hermite coefficient of 1.17949 at environmental variance 0.004. The near-$5/4$ ratio follows from the [projection formula](method.md). At $u=0.004$ and $a=0.125$, the coefficient of the uniform derivative is $1.2495733$ and the slope term carries a factor of $0.000256$. The limiting ratio is an algebraic identity. The two estimates share both paths and the assumed covariance. A test of physical halo bias would require the independent spatial selection described above.
