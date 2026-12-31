# Reproduction

## [The mean work cost of an unknown common spin axis](../science/result.md)

Run `python3 verification/check.py` from the repository root with Python 3.11 and numpy. Successful execution ends without an assertion failure. The finite examples exercise the calculation under the assumptions on the linked page. The general conclusion uses the proof there.

## Axis advice

[Proof](../science/axis-advice.md) · [Script](check_axis_advice.py)

Builds spin rotations and orders all 256 basis labels at three cap scales. It checks normalization, the conditional excitation estimate and passivity, without fitting a logarithmic coefficient.

Run with Python 3.11 or later with NumPy and SciPy at the repository root, keeping assertions enabled.

```bash
python3 verification/check_axis_advice.py
```

Expected output follows.

```text
1 2.978118
4 2.431533
16 2.229337
```
