# Barrier derivatives and the quadratic bias recurrence

[Estimator](method.md) · [Halo results](results.md) · [Bias definitions](lagrangian-bias.md)

We can obtain quadratic bias by differentiating the linear response with respect to the collapse barrier. The key is to keep the variance bin fixed. If we change variables from barrier height to variance, two explicit powers of the barrier enter the calculation. Dropping either one changes the result.

## From analytical predictions to numerical tests

| Original calculation | Physical question or method | Present test |
|---|---|---|
| June 2018 whiteboard and notebook | How does a survival factor change bias? Can the linear result yield the quadratic one? | The derivative recurrence and a check of its scaling variables |
| Chapter 4, equations 4.23–4.26 and figures 4.4–4.5 | Which downcrossings survive a surrounding cloud? | [Two absorbing barriers](equations.md#5-which-boundary-wins) and the [response of void candidates](voids.md) |
| Chapter 6, equations 6.45–6.54 | Barrier derivatives, Hertz survival and Hermite-weighted bias | Separate uniform shifts and smoothed environments |
| Chapter 7, equations 7.2–7.4 and figures 7.6–7.9 | Constructing correlated paths, missed crossings and the proximity of the linear estimate to Hertz | The same scale-free top-hat kernel, a finite-bin comparison and a quantified grid check |
| Initial simulations | Cholesky sampling, first-hit selection, conditional histograms | A memory-bounded state representation, explicit bin edges and independent batch errors |

Equation and figure numbers refer to [the 2018 thesis](#reference). We generated the plotted measurements from the [published simulation settings](reproduce.md). The original exploratory tables lack enough information to reconstruct the earlier plots exactly.

## Differentiating a survival probability

Write the crossing density in terms of a survival exponent $\psi$. To test the change of variables, we reconstruct two trial expressions from the 2018 notebook, interpreting primes as derivatives with respect to $S$.

```math
\begin{aligned}
f&=\psi_S e^{-\psi},\\
b_{10}&\overset{?}{=}\ \frac{2S}{B} \left(\frac{\psi_{SS}}{\psi_S}-\psi_S\right),\\
b_{20}&\overset{?}{=}\ b_{10}^2+\frac{2S}{B}\partial_S b_{10}.
\end{aligned}
```

The question marks indicate where the scaling argument needs a check. Start with the exact barrier recurrence for a uniform shift (equation 6.45).

```math
\begin{aligned}
b_{n+1}&=b_1 b_n-\partial_B b_n,\\
b_n&=(-1)^n \partial_B^n f/f .
\end{aligned}
```

### Where the extra terms come from

Assume the scale-free constant-barrier continuum problem so that the cumulative first-crossing probability depends only on $S/B^2$. Differentiating with respect to $S$ gives a density **per unit variance** $f=B^{-2}g(S/B^2)$. Its log-variance counterpart is $S f$. The derivative rule for a function of $S/B^2$ alone applies to $Sf$. Applying it to $f$ requires the prefactor.

```math
\begin{aligned}
b_1&=\frac{2}{B}\big[1+S \partial_S\ln f\big]\\
&=\frac{2}{B}\left[1+S\left(\frac{\psi_{SS}}{\psi_S}-\psi_S\right)\right].
\end{aligned}
```

In turn $b_n=B^{-n}h_n(S/B^2)$ has its own explicit power of $B$. The general conversion and the quadratic specialization are

```math
\begin{aligned}
b_{n+1}&=b_1 b_n+\frac{n b_n+2S \partial_S b_n}{B},\\
b_2&=b_1^2+\frac{b_1+2S \partial_S b_1}{B}.
\end{aligned}
```

The missing terms under this reading are $2/B$ and $b_1/B$, respectively. Using $\nu=B/\sqrt S$ instead also requires differentiating the explicit powers of $B$. A finite clock, a moving barrier or a non-scale-free spectrum can break this one-variable scaling. The production estimator differentiates a fixed-bin probability directly and needs none of these scaling assumptions.

### Sharp-k consistency check

For continuous sharp-k walks, $f=B\phi(\nu)S^{-3/2}$. The corrected expressions give $b_1=(\nu^2-1)/B$ and $b_2=\nu^2(\nu^2-3)/B^2$, in agreement with two direct derivatives. For example, at $S=B^2$, linear bias vanishes while the quadratic response is $-2/B^2$. The first uncorrected expression would give a spurious linear response $-2/B$. See [the sharp-k tests](../tests/test_theory.py).

### The Hertz survival approximation

Write $R=\int_0^S n_+(s) ds$ for the expected number of upward crossings. The Hertz density is $f_{\rm H}=n_+ e^{-R}$. If $b_n^+$ denotes the response of the positive-slope count, direct product differentiation gives

```math
\begin{aligned}
b_1^{\rm Htz}&=b_1^++R_B,\\
b_2^{\rm Htz}&=b_2^++2b_1^+R_B+R_B^2-R_{BB}.
\end{aligned}
```

Since $R_B<0$, survival lowers the linear response as in equation 6.52. The quadratic correction depends on both derivatives of $R$. In the [finite-bin experiment](results.md) we first difference the cumulative Hertz probability at the bin edges, then form the ratios. Agreement at linear order need not persist at quadratic order.

## A separate check on conditional histograms

We test the slope estimator used in an early calculation with six bins of $z=\delta_0/\sqrt{S_0}$. We cannot establish which thesis figures, if any, used this implementation. Under a small linear perturbation $R(z)=1+\alpha z$, use positive intervals $[j,j+1)$ and their reflections for $j=0,1,2$. Define $m_j=j+1/2$, $p_j=\Phi(j+1)-\Phi(j)$ and $d_j=\phi(j)-\phi(j+1)$. Mirroring cancels the constant term. Averaging the six slopes with probability normalizers $q_j$ gives the gain

```math
G=\frac13\sum_{j=0}^2\frac{d_j}{m_j q_j}.
```

| Convention | Linear gain |
|---|---:|
| Midpoints and exact Gaussian bin probabilities | 0.922722 |
| Midpoints and archived normalizers 0.34, 0.136, 0.021 | 0.929605 |
| Conditional means $d_j/p_j$ and exact probabilities | 1.000000 |

Run `python -m excursion_bias.legacy`. The first row attenuates a linear signal by 7.73% even if $S_0$ tends to zero at fixed standardized bin widths. This calculation assumes the parent variance is known. It does not measure an error in any archived result. For the unbinned estimator in equation 6.54, the Gaussian weighting convention used here is the probabilists' Hermite basis $H_1=z$, $H_2=z^2-1$.

## Reference

N. Ronaghi (2018). *Non-Linear Structure Formation in Cosmology and First Up-Crossing in Non-Markov Processes*. MSc thesis, Sharif University of Technology. The equation numbers follow the Persian manuscript. The English title page is dated December 2018.
