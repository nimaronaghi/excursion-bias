# From smoothing a density field to measuring bias

[Bias recurrence](notebook.md) · [Numerical method](method.md) · [First-passage theory](first-passage.md)

A walk can cross the collapse threshold three times and still represent only one first hit. It can also cross the void threshold after first entering a larger collapsing region. The calculations below show where the history of the walk enters each probability, and how that choice changes the response to a uniform perturbation.

Equation numbers follow the [original derivation](notebook.md#reference). We use $S$ for variance, $B$ for a positive single barrier and $b_n$ for a Lagrangian response of order $n$. A subscript on a function denotes a partial derivative unless it labels a crossing channel.

## 1. What the window remembers

At a fixed initial position $\mathbf x$, take a zero-mean Gaussian density contrast with isotropic power spectrum $P(k)$. A window $W$ of radius $R$ gives the smoothed contrast

```math
\delta_R(\mathbf x)=
\int \frac{d^3k}{(2\pi)^3}
\delta(\mathbf k)W(kR)e^{i\mathbf k\cdot\mathbf x}.
```

Averaging the product at two radii and integrating out the angular coordinates gives the covariance. Its diagonal is the variance, which increases as the radius shrinks for the spectra considered here.

```math
\begin{aligned}
C(R,R')&=\int_0^\infty\frac{k^2 dk}{2\pi^2}
          P(k)W(kR)W(kR'),\\
S(R)&=C(R,R).
\end{aligned}
```

For $P(k)=A k^{-2}$ each window gives $S\propto A/R$. Expressing the covariance in variance units removes the amplitude. Below $x=kR$, $m=\min(s,t)$, $M=\max(s,t)$ and $r=m/M$.

| Window | $W(x)$ | $C(s,t)/m$ |
| --- | --- | --- |
| Sharp Fourier cutoff | $\mathbf{1}_{x<1}$ | $1$ |
| Spherical top hat | $3(\sin x-x\cos x)/x^3$ | $(5-r^2)/4$ |
| Gaussian | $\exp(-x^2/2)$ | $\sqrt{2/(1+r^2)}$ |

Equations 7.2–7.4 show how the choice of window changes the covariance. The cutoff adds independent Fourier shells. The other windows reweight modes that were already contributing at the previous scale. Their increments are correlated even though the underlying field is Gaussian. See [Nikakhtar et al. (2018), §2](https://arxiv.org/pdf/1802.04207#page=2) and [Musso & Sheth (2014), equation 48](https://arxiv.org/pdf/1401.8177#page=7).

One can check the top-hat entry directly in real space. For this spectrum the unsmoothed two-point correlation at separation $\ell>0$ is $\xi(\ell)=A/(4\pi\ell)$. Let $R$ be the larger of two concentric radii and $\rho$ the smaller. The mean inverse distance to a point at radius $y\le R$, averaged over the larger sphere's volume, is $(3R^2-y^2)/(2R^3)$. Averaging this expression over the smaller sphere sets $\langle y^2\rangle=3\rho^2/5$, giving

```math
\begin{aligned}
C(R,\rho)&=\frac{3A}{8\pi R}
             \left(1-\frac{\rho^2}{5R^2}\right),\\
S(R)&=\frac{3A}{10\pi R}.
\end{aligned}
```

Dividing the two expressions recovers the table because $r=\rho/R$.

## 2. How often does a smooth trajectory cross?

Write $v=d\delta/dS$. Differentiating the variance gives $\langle\delta v\rangle=1/2$. Differentiating the top-hat covariance with respect to both arguments gives

```math
\begin{aligned}
\langle v(s)v(t)\rangle&=\frac{3s^2}{2t^3}
                       &&(s<t),\\
{\rm Var}(v(S))&=\frac{3}{2S}.
\end{aligned}
```

Define $\gamma$ as the height–slope correlation and $\Gamma=\gamma/\sqrt{1-\gamma^2}$. Thus $\gamma^2=1/6$ and $\Gamma=1/\sqrt5$ for the top hat. The Gaussian window gives $\gamma^2=1/3$ and $\Gamma=1/\sqrt2$. Gaussian conditioning at height $B$ now fixes the slope distribution, with the second parameter denoting variance.

```math
v\mid\delta=B\ \sim
\mathcal N\left(\frac{B}{2S},
                  \frac{1}{4S\Gamma^2}\right).
```

A positive slope $v$ can carry a trajectory across the barrier from a strip of width $v dS$ below it. The strip width explains the velocity weight in the [Rice crossing rate](https://arxiv.org/pdf/1802.04207#page=3). With $\nu=B/\sqrt S$, standard normal density $\phi$ and CDF $\Phi$, the truncated Gaussian integral gives

```math
\begin{aligned}
n_+(S)&=\int_0^\infty v p_{\delta,v}(B,v) dv,\\
2S n_+(S)&=\phi(\nu)
\left[\nu\Phi(\Gamma\nu)+\frac{\phi(\Gamma\nu)}{\Gamma}\right].
\end{aligned}
```

This counts every upward crossing. Approximating the first-hit density by $n_+$ is most useful at large $\nu$, where a previous crossing is unlikely. The sharp cutoff yields Brownian paths without an ordinary slope, so it requires a different calculation. [Musso & Sheth (2012)](https://arxiv.org/abs/1201.3876) discuss the positive-slope approximation.

## 3. From counts to survival

Write the rate per unit log variance as $U(\nu)=S n_+(S)$. Changing variables from variance to peak height gives the mean upcrossing count $\mathcal R$ through $S$.

```math
\begin{aligned}
\mathcal R(S)&=\int_0^S n_+(s) ds\\
&=\int_\nu^\infty\frac{2U(x)}{x} dx.
\end{aligned}
```

Writing $Q=1-\Phi$ and $z=(1+\Gamma^2)\nu^2/2$, the [integral evaluates](first-passage.md#a-closed-form-with-linear-evaluation-cost) to

```math
\mathcal R=\frac{Q(\nu)}{2}+T(\nu,\Gamma)
              +\frac{E_1(z)}{4\pi\Gamma},
```

where $T$ is Owen's function and $E_1$ is the exponential integral. As $\nu$ decreases toward zero, the last term diverges. Counting all upward crossings can yield a mean greater than one.

Let $\tau$ be the first hit and $\psi$ the negative logarithm of survival. The following relations are exact wherever a first-hit density exists.

```math
\begin{aligned}
\Pr(\tau>S)&=e^{-\psi(S)},\\
f(S)&=\psi_S e^{-\psi(S)}.
\end{aligned}
```

Hertz assumes independent crossings, so $\psi=\mathcal R$. Stratonovich also uses the joint intensity $n_2(s,t)$ of two distinct upcrossings. For the pair correlation correction $K$ define

```math
\begin{aligned}
K(s,t)&=1-\frac{n_2(s,t)}{n_+(s)n_+(t)},\\
J(s;S)&=\int_0^S K(s,t)n_+(t) dt.
\end{aligned}
```

Approximating higher crossing cumulants by these pair terms gives the [Nikakhtar et al. closure, equations 10–13](https://arxiv.org/pdf/1802.04207#page=4),

```math
\psi_{\rm Str}(S)=
\int_0^S n_+(s)\frac{-\ln[1-J(s;S)]}{J(s;S)} ds.
```

The quotient tends to one at $J=0$, recovering Hertz when the pair correction vanishes. The logarithm requires $J<1$. A numerical evaluation must also check that survival decreases. The analytical comparisons here use Hertz and the raw count. Stratonovich illustrates the additional information a pair-based prediction would require.

## 4. Barrier derivatives and quadratic bias

For a uniform perturbation $\Delta$, a fixed bin probability $p$ changes to $p(B-\Delta)$. Divide by the unperturbed probability and expand, holding both bin edges fixed.

```math
\frac{p(B-\Delta)}{p(B)}
=1+b_1\Delta+\frac12 b_2\Delta^2+O(\Delta^3).
```

Differentiating $p b_n$ once yields the recurrence in equation 6.45. The same algebra applies to a differential density or an expected count if that is the quantity being compared.

```math
\begin{aligned}
b_n&=\frac{(-1)^n\partial_B^n p}{p},\\
b_{n+1}&=b_1b_n-\partial_B b_n.
\end{aligned}
```

For a scale-free walk with a single constant barrier, the continuum density per unit variance has the form $f=B^{-2}g(S/B^2)$. The prefactor is essential. Differentiating at fixed $S$, then using $b_1=B^{-1}h(S/B^2)$ in the recurrence, gives the linear and quadratic coefficients.

```math
\begin{aligned}
B b_1 &= 2(1+S\partial_S\ln f),\\
B b_2 &= B b_1^2+b_1+2S\partial_S b_1.
\end{aligned}
```

At $S=B^2$ the Brownian one-wall density gives $b_1=0$ and $b_2=-2/B^2$. Thus even an exactly vanishing linear response can coexist with measurable curvature.

For the Hertz density $f_{\rm H}=n_+e^{-\mathcal R}$, let $b_n^+$ denote the response of $n_+$. The product rule recovers the linear subtraction of equation 6.52 and gives its quadratic extension.

```math
\begin{aligned}
b_1^{\rm Htz}&=b_1^++\mathcal R_B,\\
b_2^{\rm Htz}&=b_2^++2b_1^+\mathcal R_B\\
&\quad+\mathcal R_B^2-\mathcal R_{BB}.
\end{aligned}
```

Both derivatives follow from the lower limit of the count integral. A prime here differentiates $U$ with respect to $\nu$.

```math
\begin{aligned}
B\mathcal R_B&=-2U,\\
B^2\mathcal R_{BB}&=2(U-\nu U').
\end{aligned}
```

Since $U$ is positive, survival lowers the differential linear response. No such sign follows for the quadratic correction. For an actual bin $(s_l,s_r]$, first difference the cumulative probability $1-e^{-\mathcal R}$, then take its derivatives and normalize. We [check the scaling terms](notebook.md) against the exact sharp-k solution.

## 5. Which boundary wins?

We place two absorbing walls at $\delta=-d$ and $\delta=+c$ (section 4.3). In the reference calculation $d=2.81$, $c=1.686$ and $L=d+c$. Write $f_-$ and $f_+$ for first exits through the lower and upper walls. A lower crossing after an upper exit fails the void selection.

For sharp-k walks, let $h_z(S)=z\phi(z/\sqrt S)/S^{3/2}$. For $z>0$ this is the one-wall first-hit density. At an upper exit the walk can restart independently at distance $L$ from the lower wall. Subtracting those histories gives equation 4.23.

```math
f_-(S)=h_d(S)-\int_0^S f_+(s)h_L(S-s) ds.
```

The companion equation exchanges the two walls. Solving the coupled equations gives the sine series in equation 4.24. Put $\omega_j=j\pi/L$. The same solution has a signed image expansion, particularly useful at early times.

```math
\begin{aligned}
f_-(S)&=\frac1L\sum_{j=1}^\infty
\omega_j\sin(\omega_j d)e^{-\omega_j^2 S/2}\\
&=\sum_{k\in\mathbb Z} h_{d+2kL}(S).
\end{aligned}
```

See [Sheth & van de Weygaert (2004), appendix C](https://arxiv.org/abs/astro-ph/0311260) and [D'Amico et al. (2011), equation 8](https://arxiv.org/pdf/1011.1229#page=5). Equations 4.25–4.26 of the [original derivation](notebook.md#reference) use an approximation in the **squared** height $y=d^2/S$ with $D=d/L$.

```math
S f_-(S)\simeq
\sqrt{\frac{y}{2\pi}}
\exp\left[-\frac y2-\frac{dD^2}{4cy}
                 -\frac{2D^4}{y^2}\right].
```

The [Brownian benchmark](../excursion_bias/exit_theory.py) uses the series. Under a uniform shift the distances become $d+\Delta$ and $c-\Delta$. Their sum stays fixed. For the bin $(s_l,s_r]$, define $E_j(s)=\exp(-\omega_j^2 s/2)$. Integrating the sine series gives

```math
\begin{aligned}
w_j&=\frac{2[E_j(s_l)-E_j(s_r)]}{L\omega_j},\\
p_-&=\sum_{j=1}^\infty w_j\sin(\omega_j d).
\end{aligned}
```

Only the phase changes under the shift. The derivative operator is $\mathcal D=\partial_d-\partial_c$. For $s_l>0$, differentiating the sine factors twice gives a useful check. For the first bin, take the lower endpoint to zero after differentiation, or use the images directly.

```math
\begin{aligned}
p_- b_{1,-}&=\mathcal D p_-\\
&=\sum_{j=1}^\infty w_j\omega_j\cos(\omega_j d),\\
p_- b_{2,-}&=\mathcal D^2 p_-\\
&=2[f_-(s_r)-f_-(s_l)].
\end{aligned}
```

Over all times the lower-exit probability is $c/L=3/8$. Its unnormalized linear response is $-1/L$ and its quadratic response vanishes. The other $5/8$ exits above. Normalizing the lower branch alone to unity would erase the response of the branching probability.

A separate repeat event requires the walk to reach $-d$, return to zero and reach $-d$ again, without an upper veto. Each Brownian leg contributes the Laplace transform $\exp(-d\sqrt{2\lambda})$. Their product gives the one-wall law $h_{3d}$, with only the first distance changing under a uniform shift. For a correlated top-hat walk the incoming slope carries memory across each hit. The [simulation](../excursion_bias/exits.py) therefore retains the monitored history across each boundary.
