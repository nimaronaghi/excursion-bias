# How much does a surrounding cloud change a void?

A void candidate can be rare for two reasons. The initial density must fall far enough below the mean, and the region must avoid being swallowed by a larger collapsing patch. Correlated smoothing changes both probabilities. It can also change the response to a long-wavelength perturbation even when the effect on the abundance is small.

Three comparisons separate these effects.

| Hold fixed | Change | Question |
|---|---|---|
| Walk, lower threshold and bin edges | Include or omit an upper threshold | How much does the surrounding-cloud veto remove? |
| Both thresholds and the monitored variance range | Change the smoothing covariance | How much does the answer depend on memory? |
| Covariance and the definition of a crossing | Translate both thresholds together | How strongly does the selected population respond to an overdensity? |

The first two questions have a substantial history. The third connects them to bias. A common set of trajectories and a common binning convention let us compare all three without fitting a void catalogue. The scope is a Lagrangian first-exit experiment. Converting the result into a galaxy void size function requires another model, discussed below.

## 1. Two barriers encode two different decisions

Consider the initial, linearly extrapolated matter contrast $\delta(S)$ at one position. Increasing the variance $S$ corresponds to decreasing the smoothing radius. Write the lower threshold as $-d$ and the upper threshold as $c$, with $d,c>0$. Let $\tau_-$ be the first time $\delta$ reaches or falls below $-d$ and $\tau_+$ the first time it reaches or exceeds $c$. The two-barrier prediction for a bin $I$ is

```math
p_2(I) = \Pr(\tau_-\in I,\ \tau_-<\tau_+).
```

The one-barrier comparison uses $p_1(I)=\Pr(\tau_-\in I)$. When calculating $p_1$, a walk must continue after an upper hit.

- **Void in void.** A small underdensity can lie inside a larger one. Taking the first lower hit assigns the largest qualifying smoothing scale along that path. Both $p_1$ and $p_2$ already enforce this rule.
- **Void in cloud.** If an upper hit came first, a larger patch qualifies for collapse. The two-barrier prescription rejects the candidate. An upper hit *after* the first lower hit corresponds to a smaller scale and leaves the assignment unchanged.

[Sheth & van de Weygaert (2004), sections 4–5 and Appendix C](https://arxiv.org/pdf/astro-ph/0311260) formulated this competition. Using $c=1.686$ rejects regions inside a patch predicted to collapse. Using the spherical turnaround value near $1.06$ rejects a wider set of surroundings. Neither rule tracks how far a still-visible underdensity has contracted.

The dimensionless fraction

```math
g(I)=1-\frac{p_2(I)}{p_1(I)}
    =\Pr(\tau_+<\tau_-\mid\tau_-\in I)
```

is defined when $p_1(I)>0$. It answers a narrower question than the fraction of observed voids surrounded by overdense shells. Its denominator contains **all** first lower hits in that bin. Normalizing each histogram by its own number of successful hits would erase part of the effect. On a finite grid, lower-first, upper-first and no exit by the last node exhaust the ensemble, provided exits at the starting node are included.

### Shell crossing sets a physical reference

In a spherical underdensity, material in the interior expands faster than its surroundings. Shell crossing occurs when shells initially ordered by radius first overtake one another. [Fillmore & Goldreich (1984)](https://authors.library.caltech.edu/records/bhe6f-m9p50) studied self-similar spherical void evolution. A transition in the actual ordering of matter shells is a dynamical event. A crossing of a threshold in smoothing variance is the statistical proxy used here.

The numerical history matters. [Sheth & van de Weygaert, Appendix A, equations A29–A31](https://arxiv.org/pdf/astro-ph/0311260) gave $-2.81$. [Jennings, Li & Hu (2013), Appendix A, equations A8–A12](https://arxiv.org/pdf/1304.6087) explicitly corrected that Einstein–de Sitter numerical result. Their nonzero root obeys

```math
\begin{aligned}
\frac{\sinh\eta (\sinh\eta-\eta)}{(\cosh\eta-1)^2}&=\frac89,\\
\delta_{\rm v}&=-\frac{3}{20}\left[6(\sinh\eta-\eta)\right]^{2/3}.
\end{aligned}
```

Solving gives $\eta\simeq3.48752$, $\delta_{\rm v}\simeq-2.71718$, enclosed density $\rho/\bar\rho\simeq0.20472$ and a comoving radius increase by a factor of about $1.697$. The commonly used pair $(-2.71,1.686)$ provides a convenient comparison with [Paranjape, Lam & Sheth (2012), section 2](https://arxiv.org/pdf/1106.2041). A density ratio near $0.2$ means nonlinear contrast near $-0.8$. Neither quantity is the linear threshold.

[Moretti et al., sections 3–4](https://arxiv.org/pdf/2507.14120) derive the linear-to-nonlinear mapping and shell-crossing condition for a range of expansion histories. That calculation matters for physical parameter inference. For a controlled covariance comparison the thresholds should stay fixed, with changes to the dynamics tested separately.

## 2. A reference solution with independent increments

A sharp Fourier cutoff applied to a Gaussian field gives Brownian motion in $S$. For continuous monitoring from zero, let $L=d+c$. The lower first-exit density per unit variance has two useful representations.

```math
\begin{aligned}
f_-(S,d,L)
&=\frac{\pi}{L^2}\sum_{j=1}^{\infty}
j\sin\left(\frac{j\pi d}{L}\right)
\exp\left(-\frac{j^2\pi^2 S}{2L^2}\right)\\
&=\frac{1}{\sqrt{2\pi S^3}}\sum_{k\in\mathbb Z}
(d+2kL)\exp\left(-\frac{(d+2kL)^2}{2S}\right).
\end{aligned}
```

The eigenfunction expansion is the [Sheth–van de Weygaert result, equations 1–3](https://arxiv.org/pdf/astro-ph/0311260). [D'Amico et al. (2011), equations 5 and 8 and Appendix B.1](https://arxiv.org/pdf/1011.1229) establish the equivalent sum of Gaussian images. For small $S/L^2$, images avoid severe cancellation in the sine series. At large $S/L^2$, the first few sine modes suffice. Integrate over the same bin boundaries as the numerical walks before comparing. The multiplicity per unit $\ln\sigma$ is $2Sf_-$ for $\sigma=\sqrt S$.

The infinite-horizon lower fraction is $c/L$. For the historical $d=2.81$ and $c=1.686$ this is exactly $3/8$. See the [finite-horizon experiment](voids.md) for a controlled comparison with $d=2.717$. This is an unconditioned mass fraction in the walk model. The finite-horizon probability is smaller, and a correlated walk need not have the same eventual split.

### Checks on the linear and quadratic response

Adding a uniform $\Delta$ to every height moves the signed barriers to $-d-\Delta$ and $c-\Delta$. Equivalently the walk starts a distance $d+\Delta$ above the lower wall in a domain of fixed width $L$. [Chan, Hamaus & Desjacques (2014), equation 12](https://arxiv.org/pdf/1409.3849) give this simultaneous shift. Moving just the lower wall changes the width and answers a different question.

For a bin probability $p(\Delta)$ define $b_n^{\rm L}=p^{(n)}(0)/p(0)$. The following checks follow directly from the diffusion solution.

**Whole population.** The lower fraction is $(c-\Delta)/L$ for a starting point inside the barriers. Thus $b_1^{\rm L}=-1/c$ and $b_2^{\rm L}=0$ after integrating over all $S$. An individual bin can have substantial curvature.

**Exact bin curvature.** Treat the distance above the lower wall as a variable $x$. The lower flux $u(S,x)=f_-(S,x,L)$ satisfies the backward heat equation $\partial_x^2u=2\partial_Su$. Integrating over a bin $(l,h]$ gives

```math
p''(0)=2\left[f_-(h,d,L)-f_-(l,d,L)\right].
```

At $l=0$ the flux limit is zero for an interior starting point. The identity also holds in the one-barrier Brownian limit. It tests a second derivative with two endpoint density evaluations.

**Linear sign.** For $d\ge c$ the Brownian lower-exit response is nonpositive in every bin. To see this, choose $L/2<m<L$. On $m\le x\le L$, the difference $u(S,2m-x)-u(S,x)$ solves the heat equation with zero initial data, zero boundary at $m$ and nonnegative boundary at $L$. The maximum principle gives a nonnegative difference and hence $\partial_xu(S,m)\le0$. Continuity covers $m=L/2$.

**Late exits.** The leading sine mode gives $b_1^{\rm L}\to(\pi/L)\cot(\pi d/L)$ and $b_2^{\rm L}\to-(\pi/L)^2$. With a single lower wall, the density is $d\exp[-d^2/(2S)]/\sqrt{2\pi S^3}$, giving $b_1^{\rm L}\to1/d$ and $b_2^{\rm L}\to0$. The upper wall can reverse the sign of a late-bin response.

These are continuous **Brownian** checks. Finite monitoring changes the exit law. The heat equation in the height coordinate alone also ceases to apply once the increments have memory.

## 3. How much does correlated smoothing suppress the cloud veto?

At one extreme, $\delta(S)=G\sqrt S$ with one standard normal $G$ per path. A trajectory with $G<0$ never visits the positive wall. The two prescriptions therefore agree exactly and the lower density is half the Brownian one-wall density. This is the completely correlated limit in [Paranjape, Lam & Sheth, equation 3](https://arxiv.org/pdf/1106.2041). The real-space top-hat lies outside both exactly solvable limits.

For $P(k)\propto k^{-2}$, [Musso & Sheth (2014), equation 48](https://arxiv.org/pdf/1401.8177) give the top-hat covariance $C(s,S)=s[5-(s/S)^2]/4$ for $s\le S$. The slope is Markovian even though the height retains memory. This special spectrum allows an exact state transition between monitoring nodes. The [walk review](walk-review.md) discusses what remains unresolved between them.

| Study | Comparison | Limit on interpretation |
|---|---|---|
| [Paranjape, Lam & Sheth (2012), figures 2–3](https://arxiv.org/pdf/1106.2041) | Compare one lower barrier, two fixed barriers and an Eulerian rule allowing partial contraction. The differences are small for Gaussian-filtered index $-1.2$ walks and more visible for small voids with a top-hat and a cold dark matter spectrum. | Both filter and spectrum change between the figures. Isolating one factor requires a matched comparison. |
| [Achitouv, Neyrinck & Paranjape (2015), figure 1 and equation 9](https://arxiv.org/pdf/1309.3799) | Test drifting, diffusing barriers on correlated walks. In their setup a one-barrier approximation works well over much of the range. | Barrier drift, scatter and the handling of subvoids affect how often the veto matters. |
| [H. Y. J. Chan, Chiba & Ishiyama, conclusions](https://arxiv.org/abs/1910.02197) | High-resolution simulations find many more small voids than the simplest two-barrier prescription predicts. Velocity profiles indicate partial contraction. | A surviving underdensity can be dynamically affected even if a binary veto overstates its suppression. |
| [Verza et al. (2024), end of section 4 and section 5](https://arxiv.org/pdf/2401.14451) | Calibrate an effective moving barrier using Lagrangian minima in DEMNUni. Their profile checks find no enclosing region reaching the collapse or turnaround thresholds over the scales tested. | Selecting minima changes the sample relative to random positions. The result does not exclude cloud effects on smaller scales. |

The strength of the veto therefore warrants a direct measurement. Another distinct issue is the initial probability law. [Teuscher et al. (2026 preprint)](https://arxiv.org/abs/2607.16152) treat non-Gaussian tails with large-deviation methods in the two-barrier problem. Correlated Gaussian steps alone do not test that physics.

### Small differences in counts can hide differences in bias

For a fixed bin let $p_{\rm lost}=p_1-p_2$. All three probabilities are functions of the same imposed shift. Where the denominators are positive, differentiating the partition gives

```math
\begin{aligned}
b_{n,2}^{\rm L}-b_{n,1}^{\rm L} &=\frac{g}{1-g}\left(b_{n,1}^{\rm L}-b_{n,{\rm lost}}^{\rm L}\right),\\
g&=\frac{p_{\rm lost}}{p_1}.
\end{aligned}
```

This identity uses derivatives of probability divided by probability. It holds at every order and for either monitoring convention if used consistently. A small rejected fraction can still matter when rejected walks are unusually sensitive to the imposed shift. If rejections are rare, estimating the difference of the unnormalized derivatives on shared paths avoids dividing by a nearly zero rejected count.

The [bias review](bias-review.md) also distinguishes a uniform shift from conditioning on a smoothed environment. Gaussian weighting by a long mode of variance $a$ shifts the history along $C(S,a)/a$. Even in the widely separated limit this profile tends to $5/4$ for the scale-free top-hat above. The distinction survives changing the selection from one barrier to two.

## 4. From a walk fraction to a void size function

Given an enclosed nonlinear matter contrast $\Delta_{\rm m}$, spherical mass conservation implies $R_{\rm E}=R_{\rm L}(1+\Delta_{\rm m})^{-1/3}$. This fixes a radius relation. It still leaves a choice about mergers and volume. With $V(R)=4\pi R^3/3$, the volume-conserving prescription of [Jennings, Li & Hu, section 2.3, equation 17](https://arxiv.org/pdf/1304.6087) gives

```math
\frac{dn_{\rm Vdn}}{d\ln R_{\rm E}}
=\frac{f_-(S)}{V(R_{\rm E})}
\left|\frac{dS}{d\ln R_{\rm L}}\right|
\left|\frac{d\ln R_{\rm L}}{d\ln R_{\rm E}}\right|.
```

Conserving object number instead puts $V(R_{\rm L})$ in the denominator. For a fixed density ratio $0.2$ the predicted counts consequently differ by a factor of five at the same mapped radius. With $d=2.81$ and $c=1.686$, multiplying the Brownian fraction $3/8$ by five yields a nominal filling fraction of $1.875$. That cannot describe a disjoint partition of space. The volume prescription addresses this problem through an assumption about how regions merge during expansion.

Jennings and colleagues report agreement within 16% for their spherical dark matter sample over radii of $1$ to $15 h^{-1} \mathrm{Mpc}$. Verza and colleagues preserve the number of selected objects in their spherical mapping after calibrating a different Lagrangian population. These tests change both the input population and the mapping. A fair comparison must hold one of them fixed. A measured $f_-(S)$ alone supplies neither a calibrated physical length scale for a scale-free spectrum nor a rule for placing nonoverlapping centres.

## 5. Which observed voids correspond to the model?

**Spherical regions and watersheds.** [Neyrinck's ZOBOV](https://arxiv.org/abs/0712.3049) identifies density depressions using a Voronoi tessellation. [Sutter et al.'s VIDE](https://arxiv.org/abs/1406.1191) builds on that construction and supports survey geometry and catalogue processing. The effective radius of a basin is the radius of a sphere with the same volume. Its enclosed matter density need not be the spherical shell-crossing value. [Sutter et al.](https://arxiv.org/abs/1403.7525) track watershed regions across simulation snapshots, a direct way to examine histories that a single first-exit decision compresses.

**Sampling and galaxy selection.** [Furlanetto & Piran](https://arxiv.org/abs/astro-ph/0509148) predicted a dependence of galaxy void sizes on luminosity selection. [Nadathur & Hotchkiss, part I](https://arxiv.org/abs/1504.06510) compare sampled tracers with the full underlying matter field. [Part II](https://arxiv.org/abs/1507.00197) holds the sampling density fixed and finds roughly half as many voids for biased galaxies in their mocks as for randomly sampled matter. Random dilution therefore cannot isolate all tracer effects. [Contarini et al. (2019)](https://arxiv.org/abs/1904.01022) test cleaning and a tracer-dependent size model on simulated halo samples.

**Environmental labels.** [Lares et al.](https://arxiv.org/abs/1703.10428) separate rising integrated density profiles from those with overdense shells. [Bustillos et al. (December 2026 preprint)](https://arxiv.org/abs/2612.04198) compare five finders in Minerva mocks and report closer agreement when stacking by an integrated environmental density than by size. A measured shell is evidence about present surroundings. An upper-wall veto asks about the ordered history of the initial smoothed field. Testing their correspondence requires following the same patches.

### Survey and simulation comparisons

| Approach | What was measured or tested | Why it matters |
|---|---|---|
| [Contarini et al., BOSS DR12](https://arxiv.org/abs/2212.03873) and [Song et al., DR16](https://arxiv.org/abs/2501.07817) | The former calibrate an extended volume model using survey mocks. The latter select by ellipticity and fit an underdensity and redshift-space parameter. | Thresholds depend on catalogue construction and nuisance parameters. |
| [Rincon et al., DESIVAST](https://arxiv.org/abs/2411.00148) | The same volume-limited DESI bright-galaxy sample yields 1,461 interior voids with VoidFinder, 420 with V2 and REVOLVER pruning, and 295 with V2 and VIDE pruning. | Catalogue count alone can differ severalfold before cosmology changes. |
| [Lepinzan et al.](https://arxiv.org/abs/2506.19506) and [Lehman et al.](https://arxiv.org/abs/2502.05262) | Matched fast and full gravity simulations test a less expensive catalogue generator. Quijote-based emulators predict watershed sizes and profiles. | Both require a controlled tracer definition and validation outside the fitted sample. |
| [Salcedo, Pisani & Hamaus](https://arxiv.org/abs/2504.08221) | Forecast combined void abundances, void–galaxy correlations and galaxy clustering while varying galaxy occupation. | The cross-statistics can help disentangle tracer physics from cosmology. This is a forecast. |
| [Findlay & Nadathur, VERSUS (2026)](https://arxiv.org/abs/2605.03779) | A finder built for spherical underdensities is tested on synthetic inputs and an AbacusSummit mock. The authors report agreement over radii of $25$ to $61 h^{-1} \mathrm{Mpc}$. | Matching selection to the prediction can reduce the need for post-processing. Transfer to an arbitrary watershed sample needs its own test. |
| [Boccard et al. (November 2026 preprint)](https://arxiv.org/abs/2611.24642) | Photometric redshift scatter damps the variance anisotropically. Their tested size predictions use recalibrated barriers and restrictions on scatter and radius. | Observational smoothing can modify the same variance coordinate that the walk model regards as known. |

## 6. What void bias can validate

Several independent lines of evidence constrain the interpretation of a response measured from walks.

- [Hamaus et al.](https://arxiv.org/abs/1307.2571) relate clustering to mass compensation and discuss exclusion. [Chan, Hamaus & Desjacques](https://arxiv.org/abs/1409.3849) obtain good large-scale cross-bias agreement after fitting a watershed threshold, while fits to the auto-spectrum give less consistent bias coefficients. A fit to counts is only one test.
- [Clampitt, Jain & Sánchez](https://arxiv.org/abs/1507.08031) find a pronounced decline of inferred bias with increasing radius in an SDSS sample. [Massara & Sheth](https://arxiv.org/abs/1811.03132) show why motion of void centres matters to the evolution of density and velocity profiles. The bias of identified centres is a spatial statistic.
- [Jamieson & LoVerde, equation 22 and figure 3](https://arxiv.org/pdf/1909.05313) separate the contribution from changing tracer abundance from the response at matched tracer density. [K. C. Chan et al., figure 4 and Appendix B](https://arxiv.org/pdf/1909.03736) measure linear and quadratic responses in separate universes. In their sample, smaller and larger void abundances respond with opposite signs. They find negative quadratic bias near small absolute linear bias and positive values farther away.
- [Voivodic, Rubira & Lima, section 3.3 and Appendix A](https://arxiv.org/pdf/2003.06411) construct simultaneous halo and void abundances and linear bias with two diffusing barriers. Their treatment connects mass accounting to large-scale correlations and makes the choice of the halo population explicit.

The apparent tension between positive small-void bias in simulations and the Brownian sign check above is instructive. The sign proof concerns a Lagrangian fraction at fixed variance with $d\ge c$. Fitted thresholds for watersheds can have $d<c$. Radius shifts, tracer selection, motion and the conversion between Lagrangian and Eulerian volume also change the observable. A direct test would identify the same objects across matched backgrounds, record their Lagrangian first-exit histories and measure how many move between Eulerian radius bins.

### Reading the contribution

Correlated walks, a reduced cloud veto, two-barrier bias and quadratic void responses all have precedents. The useful numerical comparison is to put **the rejected fraction and both response orders on the same footing**. That means retaining censored paths, checking both barrier orderings, comparing one and two barriers on identical histories, and separating monitoring error from Monte Carlo uncertainty. A claim about catalogue abundances would additionally require a spectrum normalization, an evolution prescription, a tracer population and a finder.

This narrative review covers primary studies available through **12 December 2026**. Searches followed the two-barrier solution, correlated-step and moving-barrier alternatives, spherical shell crossing, volume conservation, tracer selection, separate-universe bias and survey validation. Equation and figure references use the linked versions. The review does not establish priority for any numerical estimator.
