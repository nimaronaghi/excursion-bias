# Can an unobserved exit change the sign?

[Equations](equations.md) · [Single-barrier calculation](curvature.md) · [Analysis code](../excursion_bias/void_bound.py) · [Independent batches](../results/exits/check.csv)

An excursion that goes below the void threshold between two samples can add a lower-first exit. A brief crossing of the upper wall can instead disqualify an apparent void. A check that counts only missed **lower** crossings overlooks the second possibility.

For a real-space top hat and $P(k)\propto k^{-2}$, let $p(\Delta)$ be the probability that $\delta(S)+\Delta$ exits $(-d,c)$ through $-d$ first, by $T=20$. Set $d=2.81$. We compare $c=1.686$ and $c=1.06$. All curvature bounds below concern the **unnormalized** derivative $p''(0)$. Since $p(0)>0$, its sign is also the sign of $b_2^{\rm L}=p''(0)/p(0)$.

## Fixed-horizon check

The [confirmation run](../excursion_bias/void_confirm.py) uses a fresh seed and 64 independent batches of 32,768 walks each. Both wall choices use the same residual walks. Each walk has 6,401 log-spaced observations from $a=0.055$ through 20, including both endpoints. The constant Gaussian intercept is integrated analytically. These are cumulative probabilities over the horizon. The figures below do not apply to each bin in the earlier scan.

| Quantity | Upper wall at 1.686 | Upper wall at 1.06 |
| --- | ---: | ---: |
| Estimated grid probability | 0.31749303 | 0.28194529 |
| Estimated grid curvature | 0.00944930 | −0.02679334 |
| Three estimated standard errors | 0.00302041 | 0.00336611 |
| Monitoring correction after the start | [−0.00552270, 0.00548487] | [−0.00718089, 0.00705454] |
| Early history, either direction | ±7.83 × 10⁻¹⁰ | ±0.00320665 |
| **Curvature after allowances** | **[0.00090619, 0.01795458]** | **[−0.04054699, −0.01316605]** |

Both signs survive these allowances at the chosen horizon. Lowering the upper wall changes the curvature of the lower-first probability from positive to negative. This comparison does not locate a critical wall height. Table entries are rounded after combining the contributions.

Run `python -m excursion_bias.void_bound` from the repository root to reproduce the calculation. Each displayed endpoint combines a deterministic allowance for the difference of population derivatives with three estimated Monte Carlo standard errors on the grid. The sampling allowance is a sensitivity check based on the variability of the batch means. It has no guaranteed finite-sample coverage. The numerical evaluation uses ordinary double precision.

The [simultaneous confidence analysis](confidence.md) uses the same confirmation draws and a bounded-variable inequality in place of the three estimated errors.

## 1. Keep track of both ways to disagree

First compare continuous and sampled monitoring on $[a,T]$. Include the height at $a$ in both decisions. Write $I_c$ and $I_g$ for the respective lower-first indicators and $J=I_c-I_g$.

For each wall, count every passage from the interior side of that wall to the exterior **after** $a$. Continue counting even after an exit. Let $L_-$ be continuous downcrossings minus observed downward transitions at the lower wall. Define $L_+$ analogously for upward crossings at the upper wall. Each observed transition requires a distinct continuous crossing in that interval. Thus both deficits are nonnegative.

```math
-L_+\le J\le L_-.
```

* If the walk starts outside, both decisions agree immediately. No crossing from a fictitious interior starting point is needed.
* If $J=1$, the first continuous exit is below. The next observation cannot be below, since that would record the same lower-first exit. The interval therefore contains an extra lower crossing.
* If $J=-1$, the first continuous exit must have been above. The next observation missed that upper crossing, even if it already recorded the lower one.

The same argument covers a path that exits on one side and returns repeatedly in a single interval. Exact equality at a sampled node and isolated tangencies have probability zero under the [smooth Gaussian model](curvature.md#1-account-for-misses-after-a-positive-start).

## 2. Translate the common intercept

On $[a,T]$ write the common Gaussian intercept as $A=\sqrt v Z$ with $v=5a/6$ and $Z$ standard normal, independent of the residual process. The [state representation](method.md) holds at every positive time. A uniform shift changes the normal density by a likelihood ratio whose second derivative at zero is $(Z^2-1)/v$.

Let $D_\pm=\mathbb E[L_\pm]$. The lower deficit is computed by reflecting the path. Its wall distance under a shift is $d+\Delta$, while the upper distance becomes $c-\Delta$. Both second derivatives therefore have the same orientation as differentiation twice in the respective positive distance. The [count calculation](../excursion_bias/bounds.py) subtracts sampled transitions from the integrated Rice rate, excluding the interval from zero to $a$.

```math
\begin{aligned}
(\mathbb E J)''&=\frac{\mathbb E[(Z^2-1)J]}v,\\
\frac{\mathbb E[Z^2 L_\pm]}v&=D_\pm''+\frac{D_\pm}v.
\end{aligned}
```

For the unbounded counts, finite mean Rice counts at slightly increased and decreased wall distances supply an integrable exponential envelope for the Gaussian score derivatives. The useful inequality is pathwise, before differentiation. Apply the upper and lower bounds on $J$ separately to $Z^2J$ and $-J$.

```math
\begin{aligned}
-Z^2L_+-L_-&\le (Z^2-1)J\\
            &\le Z^2L_-+L_+.
\end{aligned}
```

With $C=(D_-+D_+)/v$, the correction for monitoring between the first and last observations is bounded by

```math
-D_+''-C\ \le\ (\mathbb E J)''\ \le\ D_-''+C.
```

Differentiating a probability inequality directly would not justify this result. The positive and negative contributions to the score use different walls.

## 3. Restore the early history

Now extend continuous observation from $u$ back to $u/2$, starting with $u=a$. The new decision may gain or lose a lower-first exit. A change requires at least one crossing by $u$ starting from zero, including paths that are already outside at $u/2$. The absolute indicator difference has expectation at most

```math
q(u)=\mathcal R_d(u)+\mathcal R_c(u),
```

where $\mathcal R_B$ is the [unconditional mean number of upcrossings](first-passage.md#a-closed-form-with-linear-evaluation-cost) at distance $B$. No independence between walls is assumed. Use the intercept of the longer history, with variance $v_u=5u/12$.

Set $z_q=-\Phi^{-1}(q/2)$, with $\phi,\Phi$ the standard normal density and CDF. Over an event of probability at most $q$, the positive part of $Z^2-1$ has its largest integral in the two extreme tails. Here $z_q>1$, so this integral is $2z_q\phi(z_q)$. The negative part has magnitude at most one. A valid absolute allowance for the signed change is therefore

```math
\frac{2z_q\phi(z_q)+q}{v_u}.
```

The code evaluates this expression at $a$, $a/2$ and $a/4$. For $u\le a/8$, let $m=\min(d,c)$ and $x=\exp[-m^2/(4u)]$. The [Rice tail estimate](curvature.md#2-restore-the-missing-early-history) gives $q\le2x^2$. By Cauchy–Schwarz, the curvature increment has magnitude at most $\sqrt{2q}/v_u\le2x/v_u$. Each halving multiplies the bound by at most $2x$. Summing the remaining terms therefore costs at most $2x/[v_u(1-2x)]$ evaluated at $u=a/8$.

The exponential decay persists uniformly for shifts in a neighborhood of zero where both wall distances remain positive. It also controls the first derivative by the same argument with the linear Gaussian score. Thus the dyadic series can be differentiated twice as the starting variance tends to zero.

[Tests](../tests/test_void_bound.py) enumerate all 2,187 seven-observation histories with three possible states at each node. They independently integrate the continuous rate, each adjacent transition probability and their second derivatives across the confirmation mesh. Further checks perturb both wall distances and integrate the early Gaussian tails by quadrature. These checks concern the stated Gaussian model and monitoring protocol. They do not validate a physical void finder or calibrate a collapse threshold.
