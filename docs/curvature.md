# Can missed crossings change the sign?

[Results](results.md) · [Estimator](method.md) · [Implementation](../excursion_bias/bounds.py) · [Batch data](../results/confirmation.csv)

The independent run measured a negative quadratic response for first crossings in $1<S\le1.5$. A missed crossing can change a second derivative even when its effect on the probability is small. Here we bound the **change in curvature itself** for the real-space top-hat model. This calculation uses Gaussian translation, the first Rice moment and a count of adjacent transitions. It requires no assumption of independent upcrossings.

## Numerical conclusion

Write $p(B)$ for the probability of a first crossing in this bin. Because $p>0$, the sign of $b_2^{\rm L}=p''/p$ is the sign of $p''$. All numbers below are in units of the **unnormalized** $p''$. The upper allowances are rounded up.

| Contribution | Change toward positive curvature |
|---|---:|
| Estimated grid curvature at $B=1.686$ | −0.00370673 |
| Three estimated Monte Carlo standard errors | +0.00136589 |
| Crossings missed at the left endpoint | +0.00017770 |
| Crossings missed at the right endpoint | +0.00052040 |
| Continuous monitoring back to zero | +0.00046379 |
| **Upper value with these allowances** | **−0.00117895** |

Run `python -m excursion_bias.bounds` for the unrounded calculation. The deterministic allowances bound a difference of population derivatives. The sampling allowance uses the observed standard error of 128 independent batch means. Three standard errors are a sensitivity check with a normal approximation, **not a finite-sample coverage guarantee**. Floating-point evaluation uses ordinary double precision.

A separate [finite-sample calculation](confidence.md) uses per-path second moments and both tails. It keeps the deterministic monitoring correction and replaces the three-error heuristic.

## 1. Account for misses after a positive start

At each endpoint $s$, compare continuous and discrete monitoring over $[a,s]$, with $a=1/8$ and the starting height included in both hit events. Count upward crossings **after** the starting node. Let $M$ indicate a continuous hit but no sampled hit, and let $L$ be the continuous upcrossing count minus the sampled upcrossing count. Each upward transition at sample times requires a distinct intervening crossing. Therefore

```math
0\le M\le L,\qquad D(B)=\mathbb E L.
```

The process has continuously differentiable paths away from zero and bounded one-point densities on each compact positive interval. Tangencies at a specified level have probability zero by [Bulinskaya's lemma, theorem 1.1 in Kratz (2006)](https://doi.org/10.1214/154957806000000087). Endpoint equality also has zero probability. A path starting above threshold is already counted by both hit events.

The [state decomposition](method.md) holds on the continuous interval. Its common intercept is $A=\sqrt v Z$ with $v=5a/6$ and $Z$ standard normal independent of the residual process. Changing $B$ to $B+h$ is equivalent to weighting the process at $B$ by $\exp(-hZ/\sqrt v-h^2/(2v))$. Apply this to both $M$ and $L$. For the unbounded count, finite expected counts at $B\pm\eta$ supply exponential domination in a neighborhood of $B$. Thus

```math
\partial_B^2 \mathbb E M = v^{-1}\mathbb E[(Z^2-1)M],
\qquad
\mathbb E[Z^2 L]/v = D/v+D''.
```

Bounding the negative and positive pieces separately gives

```math
-\frac{D}{v}\le \partial_B^2\mathbb E M\le \frac{D}{v}+D''.
```

We have used the nonnegative **random count deficit** before differentiation. An inequality between two probabilities alone would not imply this result. The bin probability is the right cumulative probability minus the left. Its upper correction uses the upper bound at 1.5 and the negative of the lower bound at 1.

### Computing the count terms

Let $R(s)$ be the continuous mean number of upcrossings since zero, given in the [crossing-count derivation](first-passage.md#a-bound-on-missed-crossings). Subtract $R(a)$ and the sum of sampled upward transition probabilities after $a$. In the code this is the difference between two raw cumulative count deficits. Clipping a probability bound would spoil this step.

For a pair $s_i<s_j$, use $h=B/\sqrt{s_i}$, $k=B/\sqrt{s_j}$, correlation $\rho$, $d=\sqrt{1-\rho^2}$, $\ell=(k/h-\rho)/d$ and $r=(h/k-\rho)/d$. The pair probability is $\Phi(h)-\Phi_2(h,k;\rho)$. Its second derivative is

```math
\frac{\phi(h)}{s_i}[-h\Phi(-\ell h)-\ell\phi(\ell h)]
+\frac{\phi(k)}{s_j}[k\Phi(rk)-r\phi(rk)] .
```

Subtract the sum of these derivatives from $R''(s)-R''(a)$, with both derivatives taken in $B$. The code evaluates the arguments using a factored covariance to avoid cancellation. [Tests](../tests/test_bounds.py) compare this expression with fourth-order central differences of the count deficit on independent meshes.

## 2. Restore the missing early history

Consider continuous monitoring first from $a$, then from $a/2$, $a/4$ and so on. Extending from $2t$ back to $t$ adds a cumulative event at each endpoint. This event requires a hit by $2t$. Its probability is at most $q=R(2t)$, counting from zero so that paths already above at $t$ are covered. Use the longer interval's intercept variance $v_t=5t/6$.

For an event of probability at most $q$, the largest possible second score integral occurs in the two normal tails. Here $q<10^{-6}$, so the score is positive there. Integrating $(z^2-1)\phi(z)$ beyond $z_q=\Phi^{-1}(1-q/2)$ gives the upper allowance $2z_q\phi(z_q)/v_t$ at the right endpoint. The left contributes at most $q/v_t$ after subtraction. The implementation evaluates both terms for $2t=a$ and $a/2$.

For the remaining terms put $u=2t\le a/4$. The Rice expression gives $R(u)\le\exp[-B^2/(2u)]$ here. Indeed if $\nu=B/\sqrt u$, the Gaussian wedge is bounded by $\Phi(-\nu)$, and $E_1(x)\le e^{-x}/x$ gives an overall prefactor bounded by

```math
\frac{1}{\sqrt{2\pi}\nu}+\frac{5\sqrt5}{12\pi\nu^2}<1 .
```

Cauchy–Schwarz and $\mathbb E[(Z^2-1)^2]=2$ bound both endpoints together by $2\sqrt{2}\exp[-B^2/(4u)]/v_t$. Each halving multiplies this by at most $2\exp[-B^2/(4u)]$, so a geometric series covers the infinite tail. The exponential decay also bounds the first and second derivative series locally uniformly for positive $B$, justifying the passage to monitoring from zero.

This last step completes the correction for the **sign** in one bin. It gives neither a universal error bar on $b_2^{\rm L}$ nor a calibration of the collapse model against real haloes.
