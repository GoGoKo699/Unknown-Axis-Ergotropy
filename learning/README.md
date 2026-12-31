# What changes under a rotation of the eigenbasis?

[Project](../README.md) · [Argument](../science/result.md) · [Examples](../verification/README.md)

## Reading bridge

Start with John Watrous, [*The Theory of Quantum Information*](https://cs.uwaterloo.ca/~watrous/TQI/), 2018, chapters 4 and 7.

Majorization orders the energy achievable by rearranging eigenvalues. Unknown orientation prevents sorting each orbit member separately. Average over the orbit for a lower bound and then check that the proposed rearrangement controls each member.

The first 9 steps establish the objects needed to ask **what changes under a rotation of the eigenbasis?** The remaining 21 develop the argument for **how many energy slots does an entire orbit occupy?** Each step uses the preceding conclusions. The last step tests where the result applies.

## Foundations

Use the reading above and the [problem statement](../README.md).

**M01** · Write the unit-gap battery Hamiltonian.

**M02** · Identify the Gibbs eigenvalues at inverse temperature β.

**M03** · Compute the energy after a known inverse rotation.

**M04** · Use passivity to justify the informed benchmark.

**M05** · Define worst-axis regret for a fixed controller.

**M06** · Average the unknown direction to obtain a lower bound.

**M07** · Identify the total-spin labels on n qubits.

**M08** · Derive multiplicities by subtracting charge-shell dimensions.

**M09** · List the eigenvalues inside a spin representation.

## How many energy slots does an entire orbit occupy?

Follow the [construction and proof](../science/result.md), then compare the [finite check](../verification/check.py).

**M10** · Use rotational invariance to average each spin block.

**M11** · Order the averaged eigenvalues by comparing paired extremes.

**M12** · Prove the energy-slot assignment minimizes average energy.

**M13** · Compare multiplicity and spin dimensions outside the top sector.

**M14** · Build a rectangular entangled basis using shifts and phases.

**M15** · Compute every spin marginal of that basis.

**M16** · Map the sector bases unitarily to energy slots.

**M17** · Bound the remaining cost of the symmetric sector.

**M18** · Find a zero of the ground amplitude for pure inputs.

**M19** · Express sector weights as a tilted binomial law.

**M20** · Bound the tails of the sector distribution.

**M21** · Estimate the mean sector label relative to nq.

**M22** · Count cumulative ranks around a typical sector.

**M23** · Compare these ranks to cumulative energy degeneracies.

**M24** · Invert the logarithmic rank shift at fixed β.

**M25** · Separate fixed temperature from the weak-polarization window.

**M26** · Derive the radial Gaussian limit under uniform slot sampling.

**M27** · Couple output energy and spin length by their quantiles.

**M28** · Evaluate the likelihood ratio of the averaged populations.

**M29** · Justify convergence of the weighted energy expectation.

**M30** · Reproduce the finite regret and crossover calculations.

**Application.** Use subadditivity against the thermal product to charge axis information on disjoint intervals. [Check the argument](../science/local-discharge.md).

[Return to the result](../README.md)

## Discharging spins with an unknown axis

Read John Watrous, [*The Theory of Quantum Information*](https://cs.uwaterloo.ca/~watrous/TQI/), Cambridge, 2018, Chapters 5 and 7. Use subadditivity against the thermal product to charge axis information on disjoint intervals. Then follow the [joint argument](../science/local-discharge.md).

## How much is a coarse direction worth?

If a tip narrows the axis to an angular cap of radius M^(−1/2), why can a global reordering beat the residual energy n/M of a simple rotation?

[Starting result](../science/result.md) · [Solution](../science/axis-advice.md) · [Finite example](../verification/check_axis_advice.py)
