# Independent check with a dense covariance matrix

[Standalone solver](../validation/dense.py) · [Batch probabilities](../results/validation/dense.csv) · [Tests](../tests/test_dense.py) · [Production sign bounds](confidence.md)

We repeated the three quadratic response measurements with **2,097,152 fresh trajectories**. This calculation uses a dense Cholesky factor, a different random number generator, an explicit condition on the entire crossing history and finite differences. It imports no numerical routines from the production package.

| Event | Dense probability | Dense quadratic bias | Fine-grid quadratic bias |
|---|---:|---:|---:|
| Halo, first crossing in $(1,1.5]$ | 0.045061 | −0.08450 ± 0.02172 | −0.08244 ± 0.01006 |
| Void by 20, collapse threshold 1.686 | 0.317181 | +0.03080 ± 0.00295 | +0.02976 ± 0.00318 |
| Void by 20, turnaround threshold 1.06 | 0.281909 | −0.09329 ± 0.00331 | −0.09503 ± 0.00396 |

The signs agree. The differences are 0.09, 0.24 and 0.34 combined Monte Carlo standard errors, respectively, using independent streams. Each quoted uncertainty is one estimated standard error. The right column uses the [independent halo run](curvature.md) and the [6,401-node void run](void-bound.md). The grids differ, so these distances give a descriptive comparison only. We also [compare the generators at 160 identical nodes](diagnostics.md#comparing-two-generators-on-identical-nodes).

## Generate and inspect the data

Run from the repository root with the [replay dependencies](../requirements-replay.txt) installed. The first command summarizes the stored measurements. The second generates new batches at a fresh path and prints the same summary.

```bash
python -m validation.dense --report results/validation/dense.csv
python -m validation.dense runs/dense.csv
```

We used Python 3.12.14, NumPy 2.3.5 and SciPy 1.15.3. A single NumPy Philox stream with seed 28314657 generates 256 successive batches of 8,192 columns each. A batch draws the independent normal matrix in shape (129, 8192) before the matrix product. The archive has one row per batch and event. Columns from `minus_2h` through `plus_2h` give mean probabilities at five shifts. All shifts and events reuse those columns. Replays with another linear algebra library can differ slightly in floating point.

## A direct covariance construction

We monitor 127 geometric nodes from $a=0.0625$ to 20 and insert 1 and 1.5 exactly. Define $s$ and $t$ as the smaller and larger variance of a node pair. The real-space top-hat covariance for $P(k)\propto k^{-2}$ gives

```math
K_{ij}=\frac{5s-s^3/t^2}{4},\qquad
LL^\mathsf{T}=K-v\mathbf{1}\mathbf{1}^\mathsf{T},\qquad
\delta=LZ+A\mathbf{1}.
```

Here $Z$ is a vector of independent standard normals and $A$ is an independent scalar normal with variance $v=0.82a$. The rank-one subtraction removes exactly the covariance restored by $A$. Factoring out $K^{1/2}$ shows that the residual matrix stays positive definite for $v<1/(\mathbf{1}^\mathsf{T}K^{-1}\mathbf{1})$. On this grid the upper limit is about 0.05275, above our choice of 0.05125. Cholesky factorization runs without a diagonal adjustment. This method costs quadratic work per path in the number of scales, which is why we use a smaller grid here.

## Evaluate the events without a state update

Fix a residual path $x=LZ$. Let $M_j=\max_{i\le j} x_i$ and $u=A+\Delta$ for background shift $\Delta$. The first crossing of 1.686 falls in $(1,1.5]$ when

```math
1.686-M(1.5)\le u<1.686-M(1).
```

For a void candidate we need a lower hit at some node $j$ without any earlier upper hit. The same node cannot reach both walls. At each $j$ the qualifying offsets form a half-line. Taking the union over all nodes gives the single condition, up to equality on a set of zero probability,

```math
u\le \max_j\min\{-2.81-x_j,\ c-M_j\}.
```

We integrate these sets with the Gaussian CDF. A lower hit remains valid if a later upper crossing occurs. A path with no hit contributes zero. The first monitored point counts toward the void selection. A visit before $a$ can go undetected.

## Differentiate the measured probabilities

For each batch, compute its zero-shift probability $p_i$ and curvature $d_i$ from paired evaluations at step $h=0.002$,

```math
d_i=\frac{-p_i(2h)+16p_i(h)-30p_i(0)+16p_i(-h)-p_i(-2h)}{12h^2}.
```

Our estimate is $\bar d/\bar p$. Its standard error is the sample standard deviation of $(d_i-b_2^{\rm L} p_i)/\bar p$ across batches, divided by the square root of the batch count. This preserves the covariance of numerator and denominator. The three-point central difference at the same step changes the ratios by at most $1.1\times10^{-6}$.

A bound on finite-difference truncation follows directly from the Gaussian integral. For a half-line probability the sixth shift derivative has magnitude at most $8/(\pi v^3)$. This follows by bounding the fifth derivative of the standard normal density by its absolute Fourier integral, $\int_0^\infty t^5 e^{-t^2/2}dt/\pi=8/\pi$. Taylor expansion through order five and the sum of absolute remainder weights give an error at most $h^4/54$ times that derivative bound. The resulting absolute errors in **unnormalized curvature** are below $5.61\times10^{-9}$ per void statistic and twice that for the halo interval. This calculation assumes exact arithmetic.

The dense solver tests implementation choices under the same covariance, barriers and uniform shift. It still integrates a common Gaussian variable and observes a finite grid. It cannot validate the assumed spectrum, quantify missed history on its own or calibrate a spatial halo or void catalogue. These additional validation draws are separate from the production ensembles and do not enter the [joint confidence calculation](confidence.md).
