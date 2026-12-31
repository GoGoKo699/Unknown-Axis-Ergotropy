# Discharging a spin battery without knowing its axis

**How much mean work is lost when the discharge pulse has no calibration data?** Take n identical unit-gap Gibbs spins rotated together about an unknown orientation. A controller knowing the axis can rotate the spins back. A controller operating blindly can come within

```math
\frac{\ln n}{\beta}+O(1)
```

of that mean work in the worst orientation, for any fixed positive finite inverse temperature $`\beta`$. The leading cost is unavoidable.

One global unitary works for every axis and every spectrum. It arranges total-spin sectors by energy and pairs spin degrees of freedom with their multiplicity spaces. The resulting energy probabilities are independent of orientation outside the highest-spin sector. Even including that exception, the controller is within **1/(n+1)** energy units of the minimax optimum.

There is no bath, measurement or auxiliary register. Regret compares mean work against informed control. When a spin battery is already passive, blind control can cost energy. The [weak-polarization calculation](science/result.md#4-the-weak-polarization-window) also explains why the logarithmic formula should not be extrapolated to infinite temperature.

## Explore the result

Read the [model and proof](science/result.md) or follow the [30 learning milestones](learning/README.md). Run `python3 verification/check.py` with NumPy for the [finite checks](verification/check.py).

[Sources and connections](references/README.md) · [How to check the calculation](verification/README.md)

## Discharging spins with an unknown axis

For fixed positive finite temperature, depth d on a line incurs worst-axis mean energy regret of order n ln(d)/(βd) when d grows sublinearly. The circuit uses physical inputs for all its workspace.

[Derivation](science/local-discharge.md) · [Phase-Blind-Work-Extraction](https://github.com/GoGoKo699/Phase-Blind-Work-Extraction)

## How much is a coarse direction worth?

With M possible classical tips about the common spin axis, optimal worst-axis mean regret at fixed positive inverse temperature β is ln(max(1,n/M))/β up to bounded additive error.

[Proof and scope](science/axis-advice.md) · [Reproduce the calculation](verification/README.md#axis-advice)

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
