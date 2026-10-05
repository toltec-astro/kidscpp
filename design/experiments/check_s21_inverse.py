#!/usr/bin/env python3
"""Check a proposed prepared S21 inverse using only Python's standard library.

This research experiment does not execute Kidscpp or benchmark performance.
The forward model follows refs/kidscpp/include/kids/sweep/model.h. The
legacy arithmetic below follows the current solver, with the input I/Q scale
supplied explicitly rather than derived through its integer-division bug.
"""

from __future__ import annotations

import cmath
import json
import math
import platform
import random
from dataclasses import dataclass


@dataclass(frozen=True)
class Calibration:
    qr: float
    qc: float
    fr: float
    fp: float
    a: float
    gain: complex
    slope: complex
    intercept: complex
    scale: float

    def baseline(self, frequency: float) -> complex:
        return self.intercept + self.slope * (frequency - self.fp)


def forward(cal: Calibration, frequency: float) -> complex:
    """Generate raw I/Q from the legacy forward resonator equation."""
    x = (frequency - cal.fr) / cal.fr
    resonance = (cal.qr / cal.qc) * complex(1.0, cal.a)
    resonance /= complex(1.0, 2.0 * cal.qr * x)
    return (cal.gain * resonance + cal.baseline(frequency)) / cal.scale


def normalized_reference(cal: Calibration, frequency: float, raw: complex) -> complex:
    """Return r + i*x using complex arithmetic and explicit normalization."""
    z = (cal.scale * raw - cal.baseline(frequency)) / cal.gain
    return complex(1.0, cal.a) / (2.0 * cal.qc * z)


def legacy_arithmetic(cal: Calibration, frequency: float, raw: complex) -> complex:
    delta = cal.scale * raw - cal.baseline(frequency)
    gi, gq = cal.gain.real, cal.gain.imag
    norm2 = gi * gi + gq * gq
    u = (delta.real * gi + delta.imag * gq) / norm2
    v = (delta.imag * gi - delta.real * gq) / norm2
    denominator = 2.0 * cal.qc * (u * u + v * v)
    x = (cal.a * u - v) / denominator
    r = (cal.a * v + u) / denominator
    return complex(r, x)


def prepare(cal: Calibration, frequency: float) -> tuple[complex, complex]:
    """Four real coefficients: offset I/Q and numerator I/Q."""
    offset = cal.baseline(frequency) / cal.scale
    numerator = complex(1.0, cal.a) * cal.gain / (2.0 * cal.qc * cal.scale)
    return offset, numerator


def prepared_arithmetic(raw: complex, offset: complex, numerator: complex) -> complex:
    """Simple fused candidate; deliberately exposes extreme-range limitations."""
    di, dq = raw.real - offset.real, raw.imag - offset.imag
    denominator = di * di + dq * dq
    r = (numerator.real * di + numerator.imag * dq) / denominator
    x = (numerator.imag * di - numerator.real * dq) / denominator
    return complex(r, x)


def main() -> None:
    seed, cases = 20261004, 20_000
    rng = random.Random(seed)
    # Experiment checks, not approved science tolerances.
    atol, rtol = 1e-15, 1e-10
    names = ("normalized_complex", "legacy_scalar", "prepared_four_real")
    errors = {name: {"max_absolute": 0.0, "max_relative_complex": 0.0} for name in names}
    max_prepared_reference = 0.0
    scales = (0.25, 0.5, 2.0 / 3.0, 1.0, 1.5, 2.0, 4.0)

    for index in range(cases):
        qr = 10.0 ** rng.uniform(3.0, 6.0)
        qc = qr * 10.0 ** rng.uniform(-0.3, 1.3)
        fr = rng.uniform(1e8, 9e8)
        gain = cmath.rect(10.0 ** rng.uniform(3.0, 6.0), rng.uniform(-math.pi, math.pi))
        cal = Calibration(
            qr=qr, qc=qc, fr=fr, fp=fr * (1.0 + rng.uniform(-1e-3, 1e-3)),
            a=rng.uniform(-0.3, 0.3), gain=gain,
            slope=gain / fr * complex(rng.uniform(-10.0, 10.0), rng.uniform(-10.0, 10.0)),
            intercept=gain * complex(rng.uniform(-3.0, 3.0), rng.uniform(-3.0, 3.0)),
            scale=scales[index % len(scales)],
        )
        frequency = fr * (1.0 + rng.uniform(-10.0, 10.0) / (2.0 * qr))
        raw = forward(cal, frequency)
        expected = complex(1.0 / (2.0 * qr), (frequency - fr) / fr)
        values = (
            normalized_reference(cal, frequency, raw),
            legacy_arithmetic(cal, frequency, raw),
            prepared_arithmetic(raw, *prepare(cal, frequency)),
        )
        for name, value in zip(names, values):
            if not (math.isfinite(value.real) and math.isfinite(value.imag)):
                raise AssertionError(f"{name} produced nonfinite output in case {index}")
            for actual, wanted in ((value.real, expected.real), (value.imag, expected.imag)):
                if not math.isclose(actual, wanted, abs_tol=atol, rel_tol=rtol):
                    raise AssertionError(f"{name} failed case {index}: {value} vs {expected}")
            absolute = abs(value - expected)
            errors[name]["max_absolute"] = max(errors[name]["max_absolute"], absolute)
            errors[name]["max_relative_complex"] = max(
                errors[name]["max_relative_complex"], absolute / abs(expected)
            )
        max_prepared_reference = max(max_prepared_reference, abs(values[2] - values[0]))

    # Reproduce the existing unit test's calibration/sample as an extra anchor.
    anchor = Calibration(2.0, 4.0, 100.0, 100.0, 2.0, 1+0j, 0j, 0j, 1.0)
    if prepared_arithmetic(1+0j, *prepare(anchor, 100.0)) != complex(0.125, 0.25):
        raise AssertionError("Existing unit-test anchor failed")

    # The algebra is not a promise of floating-point range equivalence.
    extreme = []
    for raw in (complex(1e160, 0.0), complex(1e-200, 0.0)):
        expected = 1.0 / raw
        try:
            result = prepared_arithmetic(raw, 0j, 1+0j)
            outcome = "lost_representable_result" if result != expected else "matched"
        except ZeroDivisionError:
            outcome = "underflowed_denominator_to_zero"
        extreme.append({"raw_real": raw.real, "expected_r": expected.real, "outcome": outcome})

    print(json.dumps({
        "python": platform.python_version(), "seed": seed, "cases": cases,
        "component_check_atol": atol, "component_check_rtol": rtol,
        "forward_inverse_errors": errors,
        "max_prepared_vs_normalized_absolute": max_prepared_reference,
        "existing_test_anchor": "passed",
        "range_counterexamples": extreme,
        "scope": "synthetic arithmetic check; no C++ execution or performance measurement",
    }, indent=2))


if __name__ == "__main__":
    main()
