# Discharging warm spins on a line

Each of n unit-gap spins has state $`\rho_u=(I+r\,u\cdot\sigma)/2`$ with the same unknown unit vector u, $`q=(1+e^\beta)^{-1}`$ and $`r=1-2q`$. Fix $`0\lt\beta\lt\infty`$. The Hamiltonian counts ones. A calibrated rotation attains energy nq, optimal by passivity. Minimize worst-axis excess mean energy over fixed depth-d circuits of one-site and adjacent two-site unitaries on an open chain. There are no extra spins, measurements, external records or bath.

**For $`1\ll d\ll n`$ the minimax regret is**

```math
R(n,d)=\Theta_\beta\left(\frac{n\ln d}{\beta d}\right).
```

Constants may depend on the fixed temperature. A local record of the unknown axis costs energy above the thermal baseline. Conversely a reversible circuit can rotate the same spins that gave it a direction estimate, with a small fraction of each block used as workspace.

## Information retained in every interval

Let $`\tau=\mathrm{diag}(1-q,q)`$ and $`\omega_u`$ be the output. Entropies use nats. Unitarity preserves conditional entropy, so

```math
\beta(\mathrm{Tr}(H\omega_u)-nq)
=D(\omega_u\Vert\tau^{\otimes n}).
```

Relative entropy to a product dominates the sum of marginal relative entropies on disjoint intervals by subadditivity. Averaging each term over a Haar axis gives its interval Holevo information plus the nonnegative divergence of the average state from the local Gibbs product.

Partition into complete intervals of length $`3d`$. Each output interval can recover the middle d **input** spins exactly. Fill missing outputs arbitrarily, apply the inverse circuit and retain those middle spins. Any observable on them propagates forward at most d sites each way, so its input expectation is recovered. This channel is only for the proof. By data processing each interval retains at least the axis information of d input copies, and at most that of $`5d`$ copies by considering its entire input cone.

For m copies that information is $`\ln m+O_\beta(1)`$. In the [thermal spin decomposition](https://github.com/GoGoKo699/Unknown-Axis-Ergotropy/blob/ec4d96f001518360a413f00b510f97e85400186b/science/result.md) spin dimension in sector k is $`m-2k+1`$. Haar averaging changes only the spin factor, from a truncated geometric law of ratio $`e^{-\beta}`$ in its eigenbasis to the uniform law. Its original entropy is bounded by the infinite geometric entropy by comparison to that law and its mean. Sector weights are at most $`\Pr(\mathrm{Bin}(m,q)=k)/(1-e^{-\beta})`$ by summing eigenvalues on each spin ladder and bounding multiplicity by $`\binom mk`$. Thus spin dimension is proportional to m except with exponentially small probability. The entropy increase proves the claim. This extends the [disjoint light-cone argument](https://github.com/GoGoKo699/Phase-Blind-Work-Extraction/blob/7d9f305cf333627807fa35c09eedf6cdddf119f3/science/proof.md) to full-rank inputs. Summing gives

```math
\beta R(n,d)\ge\lfloor n/(3d)\rfloor(\ln d-O_\beta(1)).
```

## Making a workspace from physical inputs

On a block of M spins reserve $`O_\beta(\ln M)`$ spins as a header. Charge its entire energy. It supplies any fixed multiple of $`\log_2 M`$ working bits jointly zero except with probability $`O(M^{-3})`$ on their marginal.

1. On disjoint triples map the four-dimensional symmetric subspace to first bit zero and its orthogonal complement to first bit one. The input commutes with the symmetric projector. These bits are independent and diagonal, with zero probability $`(1-q)^2+q^2>1/2`$ by summing the four symmetric populations in the eigenbasis.
2. A reversible permutation can put the majority of three bits in the first output because each answer has four preimages. Repeat on disjoint triples of candidate bits for a fixed number of levels, keeping all unused outputs. The error map $`p\mapsto3p^2-2p^3`$ drives error to any sufficiently small **constant** p.
3. Group amplified bits into chunks of $`a=\lfloor(\log_2 M)/8\rfloor`$. A permutation sends all words of weight at most $`a/8`$ into the set with first $`\lfloor a/4\rfloor`$ bits zero. The words number at most $`2^{a h_2(1/8)}`$ with binary entropy $`h_2(1/8)\lt3/4`$. Failure per chunk is at most $`2^a p^{a/8}=O(M^{-4})`$ for sufficiently small p. A constant number of chunks suffices.

No clean wire is needed for the permutation. Decompose it into at most $`2^a`$ transpositions, each into $`O(a)`$ single-bit conditional flips along a path from one word to the other and back, skipping the last edge on the return. Each flip is a Hadamard-conjugated phase on one word. Expand its projector into $`2^a`$ commuting Pauli Z strings. Implement each phase by computing parity into one of its own wires, rotating and undoing parity. Ignore the global phase. This costs $`4^a\,\mathrm{poly}(a)=o(M)`$ depth even with local routing. All fixed wire permutations within a block take linear depth by odd-even transposition on known wire labels.

The working bits are diagonal on reduction and independent of the remaining data for each u. Garbage stays among the physical spins and is only routed. We analyze the zero component and charge M on its rare complement. The circuit never postselects.

## Three gentle pointers

Split remaining spins into three nearly equal groups for X, Y and Z. In each Pauli basis coherently add the number of minus outcomes to a separate pointer, then restore the basis. Each pointer starts in a packet

```math
f(t)=\sqrt{2/L}\sin(2\pi t/L),\quad 0\le t\lt L,
\qquad f(t)=0\quad\text{elsewhere},
```

with L a power of two of order $`\sqrt M`$. Use binary registers large enough to avoid wraparound. The overlap with the one-step translate is $`\cos(2\pi/L)`$, since the omitted cyclic term contains $`f(0)=0`$. Thus $`\sum_t|f(t)-f(t-1)|^2=O(1/M)`$.

For each pointer value y on a group of m spins estimate the corresponding component of u by $`(1-2y/m)/r`$. In the pointer marginal y is a binomial count plus an independent offset of law $`f^2`$, bounded by L. The three estimates give mean squared vector error $`O_\beta(1/M)`$ uniformly. Use a direction v obtained by normalization and angular approximation within $`O(1/\sqrt M)`$ when the estimate is within $`1/4`$ of u. Outside this region, of probability $`O_\beta(1/M)`$, allow any direction. Rotate all data spins so that v points to positive Z, controlled by the pointers. Keep the pointers. No value is read.

## Why the data can correct themselves

Fix one data spin. The effective energy observable is $`E_v=(I-v\cdot\sigma)/2`$. The final rotations leave pointer values untouched, so distinct values add incoherently in the expectation. Other spins' rotations cancel in the trace. Expand those spins in their counting bases when tracing them out. Their outcomes have independent Bernoulli weights. Let t equal the chosen pointer value minus the contribution of the **other** spins in its group. Conditional on those outcomes and the two other pointers, the operator on the chosen spin for each t is

```math
K_t=f(t)P_++f(t-1)P_-,
```

with projectors in its counting basis. The energy is the sum of $`\mathrm{Tr}(E_vK_t\rho_u K_t)`$ averaged over this background. One still has $`\mathbb E\sum_t f(t)^2\|v-u\|^2=O_\beta(1/M)`$, since omitting a Bernoulli variable shifts the estimate by at most $`2/(rm)`$.

- For $`E_u`$ the channel summed over t preserves the diagonal and multiplies off-diagonals by $`\cos(2\pi/L)`$. The energy is $`q+O(1/M)`$.
- For $`E_v-E_u`$, replacing $`K_t\rho_u K_t`$ by $`f(t)^2\rho_u`$ gives mean cost $`O_\beta(1/M)`$ because $`\mathrm{Tr}((E_v-E_u)\rho_u)=r\|v-u\|^2/4`$.
- With $`\delta_t=f(t-1)-f(t)`$ the replacement error in trace norm is at most $`2|f(t)\delta_t|+\delta_t^2`$ by expansion. Multiply by $`\|E_v-E_u\|=\|v-u\|/2`$ and sum. Cauchy–Schwarz with the two squared-error bounds above gives $`O_\beta(1/M)`$.

Thus the M spins incur only bounded additional data cost. The header adds $`O_\beta(\ln M)`$.

## Linear depth on the line

All arithmetic and controls fit in $`O_\beta(\ln M)`$ working bits. The gate model allows prescribed one- and two-spin unitaries.

- Prepare the packet by a length-L Fourier transform of the normalized difference of basis words 1 and $`L-1`$, up to phase, with higher bits zero. The two-word superposition needs a Hadamard and fixed flips, phases and controlled flips. For addition use the Fourier transform of the full pointer. Each data bit now needs one controlled phase with each pointer bit. Swap contiguous registers past one another, applying a phase at every crossing. Alternating disjoint adjacent swaps take linear depth. Reverse the layout, undo the Fourier transform and restore the data basis.
- Round component estimates to a grid of step $`O(1/\sqrt M)`$ by fixed multiplication and rescaling with bounded ranges depending on r. Choose the largest absolute component as positive x by a signed coordinate permutation of determinant one. Compute azimuth $`\arctan(y/x)`$ and elevation $`\arctan(z/\sqrt{x^2+y^2})`$ for this reordered vector. Clip denominators below $`1/4`$. In the accurate region x exceeds this constant for large M. The formulas have bounded derivatives in every selected chart there. Rounding intermediate products and functions to the same accuracy thus gives direction error $`O_\beta(1/\sqrt M)`$ relative to the normalized estimate. Elsewhere use bounded clipping.
- One-variable tables for reciprocal, square root away from zero and arctangent each have $`O_\beta(\sqrt M)`$ entries. XOR a precomputed value into a fresh register controlled on equality with its argument. Compute and undo the equality test with linear scratch in the bit length. Comparisons and fixed-point products use reversible binary adders, for example accumulating bit-controlled shifted summands into a double-width register and clearing carries after each addition. Keep the constant number of intermediate words. With local routing inside the header this costs $`O_\beta(\sqrt M\,\mathrm{polylog}(M))=o(M)`$ depth.
- Apply the coordinate permutation as a spin rotation and then rotate by the two angles to align the estimated direction. Use a constant number of register-crossing sweeps, one per fixed control or rotation axis. Rotations about the same axis add bitwise. These sweeps cost $`O(M)`$ depth.

Depth is at most $`K_\beta M`$ for large M. Partition into nearly equal blocks of length at most $`\lfloor d/K_\beta\rfloor`$ by rounding the number of blocks up. Since $`d\ll n`$, all lengths are of order d. Parallel operation gives the upper bound without an expensive leftover tail. Constants can be large. No uniformity at infinite or zero temperature, gate noise tolerance or single-run work guarantee is asserted.

For background see John Watrous, [*The Theory of Quantum Information*](https://cs.uwaterloo.ca/~watrous/TQI/), 2018, §§5.2 and 7.1–7.2. Data processing tracks surviving axis information. The symmetric projector on three inputs supplies the first bias for the circuit.

[Overview](../README.md)

[Companion analysis in Phase-Blind-Work-Extraction](https://github.com/GoGoKo699/Phase-Blind-Work-Extraction/blob/main/science/local-discharge.md). Reverse a middle light cone, then compare sharp counts with a smooth pointer made from the input spins.

[Reproduce the finite checks](../verification/check_local_discharge.py). The calculation tests examples and constants. The asymptotic conclusions use the proof above.
