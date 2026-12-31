# The mean work cost of an unknown common spin axis

The battery consists of n unit-gap spins. One controller acts on the entire battery by a single fixed unitary. A broad range of uncertainty about the input can be handled by the same control. The price relative to a calibrated discharge grows logarithmically when the polarization is fixed and strictly between zero and one.

## 1. Operational question

Let $`H=\sum_{i=1}^n |1\rangle\langle1|_i`$. For inverse temperature $`\beta\ge0`$, put $`q=1/(1+e^\beta)`$. Every spin is independently prepared with the same density operator $`\rho=V\,\mathrm{diag}(1-q,q)V^\dagger`$ for one unknown rotation V. The initial energy can depend strongly on the axis. An informed controller applies the inverse rotation and reaches mean energy nq. This is optimal by passivity since output eigenvalues are then in decreasing order with increasing energy.

Measure work by mean energy removed, with no bath, measurement, record, extra spins or external source of randomness. Arbitrary driven global unitaries are allowed. The regret relative to the informed controller is exactly the excess final energy. Write

```math
R_n(q)=\min_U\max_V\left[\mathrm{Tr}(H U\rho^{\otimes n}U^\dagger)-nq\right].
```

**Results.** One deterministic unitary depending only on n achieves this minimax value to within $`1/(n+1)`$ simultaneously for all spectra. For every fixed $`0\lt\beta\lt\infty`$,

```math
R_n(q)=\frac{\ln n}{\beta}+O_\beta(1).
```

We also give the transition when the polarization itself shrinks. Regret does not imply guaranteed positive work. If the supplied state is already passive, any excess is a cost of operating blindly.

## 2. The Haar bound and a single control

Decompose n spin halves into total-spin representations indexed by $`k=0,\ldots,\lfloor n/2\rfloor`$. Spin $`j=n/2-k`$ has dimension $`d_k=n-2k+1`$ and multiplicity

```math
m_k=\binom nk-\binom n{k-1}
=\frac{d_k}{n-k+1}\binom nk ,
```

taking a binomial coefficient with negative lower index to be zero. Indeed each spin-j representation contributes one state at every excitation number from k to $`n-k`$, and the full number-l shell has dimension $`\binom nl`$. Subtracting adjacent counts gives the formula. The decomposition is the spin-half instance of [Schur–Weyl duality](https://arxiv.org/abs/quant-ph/0102027).

Within sector k the aligned product density is a diagonal spin matrix with entries

```math
p_l=(1-q)^{n-l}q^l,\qquad k\le l\le n-k ,
```

tensored with identity on multiplicity. Rotations act only on the spin matrix. The Haar-averaged input is scalar in each sector, with eigenvalue $`\lambda_k=d_k^{-1}\sum_{l=k}^{n-k}p_l`$. These eigenvalues decrease weakly with k for every spectrum. Removing the two extremes of a symmetric interval lowers its average because paired terms are proportional to $`\cosh(\beta(n/2-l))`$. The statement at pure input follows by continuity.

Write $`E_{\rm av}`$ for the passive energy of this averaged state. It is obtained by listing $`d_km_k`$ copies of each $`\lambda_k`$ in increasing k and filling all output slots in ascending energy. This gives the minimum average energy because squared moduli of a unitary form a doubly stochastic matrix, and sorting is optimal over all permutations. A maximum over axes is at least this average.

### Removing the axis dependence inside sectors

For $`k\ge1`$ we have $`m_k\ge d_k`$, since $`\binom nk\ge n\ge n-k+1`$. Use $`d=d_k,\ m=m_k`$ in this paragraph. Choose an orthonormal basis of the sector with vectors

```math
|b_{a,s}\rangle=\frac1{\sqrt d}\sum_{r=0}^{d-1}
e^{2\pi i ar/d}|r\rangle\, |(r+s)\bmod m\rangle ,
\quad 0\le a\lt d,\quad 0\le s\lt m .
```

Different shifts are orthogonal after matching the first index. Fourier orthogonality separates the remaining vectors. Their spin marginals are $`I_d/d`$ because all m-register labels within one vector are distinct. Map these vectors to the output energy slots assigned to sector k. Every assigned slot then has population $`\lambda_k`$ on **every** axis. No measurement of k or random choice is required.

For $`k=0`$ the multiplicity is one and the n+1 slots are the ground state and all one-excitation states. Send any spin basis to these slots. The sector weight $`w_0=(n+1)\lambda_0`$ is independent of V. Its output energy is at most $`w_0`$, whereas the Haar contribution is $`nw_0/(n+1)`$. Consequently this single U obeys

```math
E_{\rm av}-nq\le R_n(q)\le
\max_V\mathrm{Tr}(H U\rho^{\otimes n}U^\dagger)-nq
\le E_{\rm av}-nq+\frac{w_0}{n+1}.
```

The endpoints illustrate why the last correction matters. At $`q=1/2`$ every controller has zero regret. At $`q=0`$ the optimum is exactly one for $`n\ge1`$. For any U the overlap of the output with the ground vector on coherent product inputs is a homogeneous polynomial of degree n in two complex amplitudes. It either vanishes identically or has a projective zero. At that orientation the energy is at least one, attained in the worst case by the construction. The Haar value alone would give only $`n/(n+1)`$.

## 3. Why the loss is logarithmic

Fix $`0\lt q\lt1/2`$ independently of n. A slot in sector k carries eigenvalue $`\lambda_k`$. Summing its whole sector gives the probability

```math
w_k=d_km_k\lambda_k
=\Pr\{B=k\}\,
\frac{n-2k+1}{n-k+1}\frac{1-r^{d_k}}{1-r},
\qquad B\sim\mathrm{Bin}(n,q),\quad r=\frac{q}{1-q}.
```

The multiplying factor is bounded by $`1/(1-r)`$. Work on the typical set $`|k-nq|\le n^{2/3}`$. Its complement has exponentially small probability in $`n^{1/3}`$ by the binomial tail bound and hence contributes $`o(1)`$ even to an energy of size n. On this set the factor is $`1+O_q((1+|k-nq|)/n)`$, by differentiating the rational factor near q and noting exponential suppression of $`r^{d_k}`$. Thus

```math
\sum_k w_k k=nq+O_q(1).
```

Indeed subtract nq before estimating the expectation difference and use the binomial second centered moment $`nq(1-q)`$.

A typical sector has $`d_km_k`$ between two positive constant multiples of $`n\binom nk`$. The previous sector already has the same order. Summing all earlier sectors costs at most another constant factor because the adjacent downward ratios of binomial coefficients are bounded away from one near and below k. Every assigned rank in sector k is therefore of order $`n\binom nk`$. This rank counts **all** states up to that slot, starting at one.

Let $`L(l)=\sum_{u=0}^l\binom nu`$ count output slots through energy l. Near k it is comparable to $`\binom nl`$ by the same ratio estimate. Every assigned energy l in this sector lies between k and $`k+C_q\ln n`$ for large n. The lower bound follows from $`L(k)=O_q(\binom nk)`$. For the upper bound, the ratios on the next $`C_q\ln n`$ steps exceed a fixed number greater than one, so choose $`C_q`$ large enough to exceed the required factor n. Now $`L(l-1)`$ and $`L(l)`$ are both comparable to $`\binom nl`$. The rank between them gives

```math
\begin{aligned}
\ln n+O_q(1)
&=\ln\frac{\binom nl}{\binom nk}\\
&=\sum_{u=k}^{l-1}\ln\frac{n-u}{u+1}
=(l-k)\beta+o(1).
\end{aligned}
```

The final error is uniform because each summand differs from $`\beta=\ln((1-q)/q)`$ by $`O_q(n^{-1/3})`$ on this range. Thus the extra factor n in rank costs $`(\ln n)/\beta+O_q(1)`$ units of energy on every typical slot. Averaging proves the claimed regret.

## 4. The weak-polarization window

The fixed-temperature expansion is not uniform as the spectrum becomes flat. Here is an explicit limiting answer for $`\beta=b/\sqrt n`$ with fixed $`b\ge0`$. Let Y be the length of a standard three-dimensional real Gaussian vector, let $`S(y)=\Pr(Y\ge y)`$, and let $`\Phi`$ be the standard normal distribution function. Define

```math
L_b(y)=e^{-b^2/8}\frac{\sinh(by/2)}{by/2}
```

by continuity at zero. Then

```math
\lim_{n\to\infty}\frac{R_n(q)}{\sqrt n}
=\frac b4+\frac12\,\mathbb E\!\left[
L_b(Y)\Phi^{-1}(S(Y))\right].
```

To prove this, sample a uniform slot in the sorted list, weighting all slots equally before applying their populations. The sector variable $`Y_n=d_k/\sqrt n`$ has probabilities $`d_k^2\binom nk/[(n-k+1)2^n]`$. The centered binomial local limit from Stirling's formula gives the density $`\sqrt{2/\pi}\,y^2 e^{-y^2/2}`$ on the positive half-line, with lattice spacing $`2/\sqrt n`$. Explicitly the binomial masses on compact y ranges are asymptotic to $`(2/\sqrt n)e^{-y^2/2}/\sqrt{2\pi}`$ and the prefactor tends to $`2y^2`$. Tails are bounded by binomial sub-Gaussian tails weighted by at most $`2Y_n^2`$, so convergence holds with every fixed exponential moment.

For the same uniform slot the standardized output energy $`Z_n=(2l-n)/\sqrt n`$ has the fair binomial limit of a standard normal. In the sorted assignment $`Y_n`$ is decreasing and $`Z_n`$ increasing in the slot rank. Couple all ranks by rounding up one uniform variable times $`2^n`$. Quantile convergence for continuous strictly increasing limiting distribution functions gives the pair $`(Y,\Phi^{-1}(S(Y)))`$ almost surely under this coupling.

The density relative to uniform slots is exactly

```math
2^n\lambda_k=
\frac{\sinh(d_k\beta/2)}
{d_k\sinh(\beta/2)\cosh(\beta/2)^n}.
```

It tends to $`L_b(Y)`$ and is bounded by $`e^{bY_n/2}`$ by the original average of product weights. The exponential bounds and bounded fourth moments of $`Z_n`$ make their product uniformly integrable by Cauchy–Schwarz. Taking the weighted expectation of output energy and using $`q=1/2-b/(4\sqrt n)+O_b(n^{-3/2})`$ proves the formula.

## 5. Comparison and costs

The controller is specified by a spin decomposition, a rectangular entangled basis change and an energy-slot permutation. It requires only the n supplied spins in the mathematical unitary model. No claim is made for efficient gate synthesis, locality or fluctuations of extracted work.

[Šafránek, Rosa and Binder](https://arxiv.org/abs/2209.11076) consider coarse-grained knowledge obtained from measurements. [Canzio and collaborators](https://arxiv.org/abs/2509.08899) optimize fixed control with a mean-energy promise. [Krattenthaler and Slater](https://arxiv.org/abs/math/9705212) analyze Bayesian spectra in universal quantum coding. Here the unknown axis is common to all copies and the criterion is excess final energy for the worst axis under a deterministic battery-only unitary.

[Phase-Blind Work Extraction](https://github.com/GoGoKo699/Phase-Blind-Work-Extraction/tree/7d9f305cf333627807fa35c09eedf6cdddf119f3) charges local circuit depth for a pure equatorial source. [Universal Quantum Work](https://github.com/GoGoKo699/Universal-Quantum-Work/tree/3fb8e9dca2eaec4c1ab449323820c2f97251c15b) uses thermal operations with a battery. [Collective Fluctuation Work](https://github.com/GoGoKo699/Collective-Fluctuation-Work/tree/30c7890d48cba0034389470be332baa5c4ec7dfd) restricts control to permutation-invariant unitaries. The present basis change explicitly uses multiplicity spaces, which that symmetry would prevent.

The [reproduction script](../verification/check.py) checks rectangular basis populations against an arbitrary complex spin matrix and computes the Haar lower energy by exact integer slot counts.

## How much is a coarse direction worth?

With M possible classical tips about the common spin axis, optimal worst-axis mean regret at fixed positive inverse temperature β is ln(max(1,n/M))/β up to bounded additive error. See the [derivation and assumptions](axis-advice.md).
