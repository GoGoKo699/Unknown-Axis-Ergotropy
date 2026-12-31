# How much is a coarse direction worth?

[Overview](../README.md) · [Starting result](result.md) · [Finite check](../verification/check_axis_advice.py)

## The information resource

In the [spin battery model](result.md) fix a known 0 < β < ∞. An informed helper sends one of M labels depending on the common orientation alone. Each label chooses one global unitary. There is no register supplied in addition to the spins. We price the size of the classical alphabet, excluding the cost of acquiring and erasing the advice. With q = 1/(1+exp β), the minimum worst-axis final energy above nq is

```math
\frac{\ln(\max(1,n/M))}{\beta}+O_\beta(1),
```

uniformly in M ≥ 1. The additive estimate concerns the logarithmic regime. Simple rotation alone gives O(n/M) when M exceeds n.

## The entropy that a tip can remove

Draw a Haar axis. The orientation average is maximally mixed on every spin sector conditional on k, including the multiplicity factor. Rotation removes the directional information only on the spin factor of dimension n−2k+1. Before averaging its normalized spectrum is a truncated geometric distribution of ratio exp(−β), of uniformly bounded entropy. The [sector concentration](result.md) puts k within n^(2/3) of nq except with exponentially small probability in n^(1/3). Thus averaging increases entropy by ln n + O(1) nats. Conditioning on the tip can decrease average entropy by at most ln M by the classical label entropy bound. The conditional unitaries preserve those entropies. Relative entropy to the unrotated thermal product bounds excess mean energy below by the excess entropy divided by β. Averaging gives the lower bound, along with passivity.

## Sorting a cap into energy shells

Cover the sphere by M caps of angular radius at most C/√M. A maximal separated net has this property by disjoint half-radius cap areas, enlarging C for small M. The helper names a cap and the controller rotates its center to the ground axis. Use the total-spin basis indexed by k, distance l from the highest magnetic weight within that spin, and multiplicity index. The sector probabilities are unchanged. At residual angle α the expected l conditional on k is at most a constant plus n(1−cos α), since the mean spin vector rotates rigidly. Hence E l ≤ C_β L for L = max(1,n/M).

Give each basis vector a score

```math
\beta k+2\ln(1+\ell/L).
```

Map the vectors in increasing score to increasing physical energies by a single permutation of bases. These are basis labels only. No measurement is required. To bound the assigned energy let t be this score and u = t/β. For fixed l′ the allowed k′ satisfy k′ ≤ u−(2/β) ln(1+l′/L). Their multiplicities telescope to one binomial coefficient at the largest admissible index, or zero when negative.

For a typical k we have k ≤ u ≤ k+O_β(ln n). Uniformly for 0 ≤ j ≤ floor(u), the ratio of binom(n,j) to binom(n,floor(u)) is at most exp(−(3β/4)(floor(u)−j)) for sufficiently large n, by successive ratios. Hence the cumulative rank is bounded by

```math
C_\beta\binom{n}{\lfloor u\rfloor}\sum_{\ell'\ge0}(1+\ell'/L)^{-3/2}
\le C'_\beta L\binom{n}{\lfloor u\rfloor}.
```

Uniformly within O_β(ln n) above floor(u) the log of each successive binomial ratio is β + O_β(n^(−1/3)). Thus one energy shell at floor(u)+ceil(ln L/β)+O_β(1) already has room for that rank. Taking expectations, the logarithmic score penalty has bounded mean by Jensen. Atypical sectors cost o(1) in mean, and E k = nq+O_β(1) by the original calculation. This proves the upper bound with the same coefficient. The tip need not identify the true axis to the resolution of the whole block.
