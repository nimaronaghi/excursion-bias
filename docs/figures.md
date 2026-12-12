# Figures and captions

[Paper (PDF)](../paper/note.pdf) · [LaTeX source](../paper/note.tex) · [Reproduce the figures](reproduce.md) · [Equations](equations.md) · [Supplemental figure on bin width and horizon](diagnostics.md)

All plots use dimensionless linear density contrast $\delta$, variance $S=\sigma^2$ and a Gaussian field with $P(k)\propto k^{-2}$. Densities are probabilities **per unit variance** unless the legend specifies a crossing count. Every histogram divides by the initial sample size and bin width. The filters have the same marginal variance. Correlations between scales are different.

Open a figure to download its 180 mm PDF. Text, axes, marked paths, histograms and curves are vector graphics with embedded TrueType fonts. The translucent ensemble backgrounds are rasterized at 600 dpi. Separate 400 dpi PNGs serve as previews. The [plotting code](../excursion_bias/figures.py) and [trajectory panels](../excursion_bias/plates.py) use STIX typography, redundant colour and line encodings, and a common variance axis within each comparison.

## 1. First upcrossing

[![Selected paths, first upcrossing and first-hit density in two filters](../results/haloes.png)](../results/haloes.pdf)

**First passage through the collapse barrier.** The upper panels show 256 display paths per filter. A highlighted path first crosses $+1.686$ at the dot. A diamond in (b) marks a later upcrossing. Panels (c) and (d) show first-hit histograms with $\Delta S=0.25$ for 2,097,152 Brownian walks (c) and 4,194,304 correlated walks (d). The solid line in (c) is the reflection solution $h_c(S)$. In (d) the solid staircase integrates the common Gaussian intercept on the same residual walks. The dashed curve counts all positive-slope crossings. The ordinate counts crossings per unit variance. For first hits it is a probability density. The dashed rate can include returns.

The stacked layout was inspired by [Nikakhtar et al. (2018), figure 1](https://arxiv.org/pdf/1802.04207#page=2). For figures 1 and 4, the Brownian sampler takes bridge steps of $1/16$. The top hat uses 637 nodes from 0.0625 with $\Delta\ln S\le0.0125$. Panels (e) and (f) show sampled minus reference bin mass divided by its Monte Carlo standard error, with a shaded $\pm2$ guide. Brownian references integrate the exact law over each bin and use its binomial variance. The top-hat error uses paired batch differences. The first void bin has zero observed hits and is omitted from both residual panels. No amplitudes were fitted.

Display paths are newly simulated on a separate linear grid with spacing 0.02. The vertical view stops at $|\delta|=12$. Opacity differs between filters to balance the denser Brownian strokes. Background ink density is illustrative. Markers interpolate the first segment that crosses in the displayed polyline. The examples were selected for legibility and do not enter the histograms. [Data](../results/exits/histograms.csv) · [PDF](../results/haloes.pdf)

## 2. Quadratic halo response

[![The shaded variance bin has opposite signs for the first-hit estimate and the mean count approximation](../results/quadratic.png)](../results/quadratic.pdf)

**Effect of counting returns.** For a top hat and $B=1.686$, panel (a) enlarges the low-curvature part of figure 3(b). It shows quadratic Lagrangian response with a logarithmic variance axis for bins starting at $S=1$. Panel (b) compares predictions within the shaded interval $(1,1.5]$. The Rice triangle and Hertz square are deterministic bin predictions. The main run uses 8,388,608 residual walks. The independent confirmation diamond uses 4,194,304. The respective grids use 541 nodes from 0.125 to 20 with $\Delta\ln S\le0.01$ and 705 nodes with $\Delta S=1/512$ from 0.125 through 1.5. Error bars give $\pm1.96$ Monte Carlo standard errors and exclude monitoring uncertainty. [Data](../results/main/summary.csv) · [Confirmation](../results/confirmation.csv) · [PDF](../results/quadratic.pdf)

## 3. Response and precision

[![Linear and quadratic responses and the precision benefit of integrating out a common Gaussian intercept](../results/precision.png)](../results/precision.pdf)

**Uniform shifts and variance reduction.** At $B=1.686$, using the top-hat main grid of figure 2, panels (a) and (b) extend the comparison over all ten bins. Each point represents a bin statistic at its geometric centre. Lines connect neighbouring estimates. Error bars use the convention of figure 2 and may be smaller than a marker. Panel (c) divides the Monte Carlo error of the sampled-intercept estimator by that of the conditional estimator, using paired paths. Unity means equal precision. Horizontal spans in (c) give the actual bin widths. Precision depends on binning. Edges are 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16 and 20. At a start of 0.125 the median quadratic ratio is 4.18. [Anchor sensitivity](method.md#what-the-precision-ratio-depends-on). [Data](../results/main/summary.csv) · [PDF](../results/precision.pdf)

## 4. First downcrossing

[![Lower-first barrier exits under two smoothing filters](../results/voids.png)](../results/voids.pdf)

**Void candidates and the cloud veto.** The black paths in (a) and (b) first hit $-2.81$ before $+1.686$. Each orange dashed path reaches the upper wall first. Its later lower crossing (cross symbol) is vetoed. Panels (c) and (d) give the first lower exit density, with the same grids and bins as figure 1. The 2,097,152 Brownian walks and 4,194,304 top-hat walks each contribute at most once. The dashed lines drop the upper veto. Solid curves use the Brownian two-barrier series (c) and conditional integration (d). The residuals in (e) and (f) use the first-exit reference with the same convention as figure 1. The Brownian solution integrates to $3/8$ over infinite variance. No curve has a fitted amplitude. [Data](../results/exits/histograms.csv) · [PDF](../results/voids.pdf)

## 5. Cumulative bias

[![A negative cumulative quadratic response occurs for the turnaround veto with correlated steps](../results/void-response.png)](../results/void-response.pdf)

**Sensitivity to the surrounding region.** Columns separate sharp-k theory (a, c, e) from the monitored top hat (b, d, f). The lower wall is $-2.81$. The 4,194,304 top-hat walks use the 637-node grid of figure 1. The top row measures the percentage of lower hits rejected by a previous upper hit. The next two rows use the linear and quadratic responses for all accepted crossings through $T$, starting at zero for Brownian motion and including the first monitored point for the top hat. All thresholds use the same histories within a filter. Curves sample horizons every 0.5 from 4 to 20 to focus on late-time differences. For clarity the top-hat markers appear every fourth evaluation. At 20, the quadratic estimates for collapse and turnaround are $+0.0358\pm0.0021$ and $-0.0944\pm0.0025$ (one standard error). Shading in (b, d, f) spans $\pm1.96$ estimated standard errors and is often thinner than the stroke. Adjacent estimates are correlated. [Batches](../results/exits/top.csv.gz) · [Horizon 20](../results/exits/responses.csv) · [PDF](../results/void-response.pdf)

## 6. Separated return

[![A second downcrossing after a return to the mean and two completion densities](../results/repeats.png)](../results/repeats.pdf)

**Completion of a second passage.** Panel (a) shows a selected top-hat path hitting $-d$, returning to zero and hitting $-d$ again. No upper veto applies. With $d=2.81$, panel (b) compares completion densities on one logarithmic scale. Points are centred on bins of width one. Bars show pointwise 95% Wilson score intervals. Open downward triangles show the upper endpoint for bins with zero hits. The grids and sample sizes are those of figure 1, with 2,097,152 Brownian and 4,194,304 top-hat walks. The illustration uses a separate grid with spacing 0.04. The solid curve in (b) is the Brownian renewal density $h_{3d}(S)$. The short horizontal segments integrate that density over the same unit bins as the sampled points. In $(2,3]$ the bin mean is $1.13\times10^{-6}$, almost twice the value of the density at the midpoint. [Data](../results/exits/histograms.csv) · [PDF](../results/repeats.pdf)
