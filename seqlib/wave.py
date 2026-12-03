"""Bounded deterministic sampling of sinusoidal superpositions (no UI or audio I/O)."""
from __future__ import annotations

import math
from itertools import islice

from seqlib.result_summary import integer

MAX_COMPONENTS = 32
MAX_SAMPLES = 100_000
MAX_EVALUATIONS = 1_000_000


def _finite(value, name):
    if type(value) not in (int, float):
        raise ValueError(f"{name} must be a finite number")
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} must be a finite number") from exc
    if not math.isfinite(result):
        raise ValueError(f"{name} must be a finite number")
    return result


def sample_wave(components, *, sample_rate_hz, samples, offset=0):
    """Sample offset + sum(A*sin(2*pi*f*t + phase_rad)) at t=n/sample_rate_hz.

    Each component is a mapping with frequency_hz, amplitude and optional
    phase_rad. Frequencies must be nonnegative and strictly below Nyquist
    (zero is allowed); no implicit aliasing, filtering or physical medium.
    Output uses ordinary float arithmetic and explicit time coordinates.
    """
    rate = _finite(sample_rate_hz, "sample_rate_hz")
    offset = _finite(offset, "offset")
    integer(samples, "samples", 1)
    if rate <= 0 or samples > MAX_SAMPLES:
        raise ValueError("positive sample rate and 1..100000 samples required")
    try:
        items = list(islice(iter(components), MAX_COMPONENTS + 1))
    except TypeError as exc:
        raise ValueError("components must be an iterable of mappings") from exc
    if not 1 <= len(items) <= MAX_COMPONENTS or samples * len(items) > MAX_EVALUATIONS:
        raise ValueError("wave exceeds component or evaluation limit")
    parsed = []
    for item in items:
        if (not isinstance(item, dict)
                or not {"frequency_hz", "amplitude"} <= item.keys()
                or not item.keys() <= {"frequency_hz", "amplitude", "phase_rad"}):
            raise ValueError("component requires frequency_hz, amplitude and optional phase_rad")
        frequency = _finite(item["frequency_hz"], "frequency_hz")
        amplitude = _finite(item["amplitude"], "amplitude")
        phase = _finite(item.get("phase_rad", 0), "phase_rad")
        if frequency < 0 or (frequency != 0 and frequency / rate >= 0.5):
            raise ValueError("frequency must be nonnegative and strictly below Nyquist")
        parsed.append({"frequency_hz": frequency, "amplitude": amplitude, "phase_rad": phase})

    try:
        bound = math.fsum([abs(offset), *(abs(c["amplitude"]) for c in parsed)])
    except OverflowError as exc:
        raise ValueError("wave amplitude bound overflows") from exc
    if not math.isfinite(bound) or not math.isfinite((samples - 1) / rate):
        raise ValueError("wave amplitude or time range overflows")

    # Calculate every phase from the sample index, not repeated time increments.
    terms = [(c["frequency_hz"] / rate, c["amplitude"],
              math.remainder(c["phase_rad"], math.tau)) for c in parsed]
    times = [n / rate for n in range(samples)]
    values = [
        math.fsum([offset, *(amp * math.sin(math.tau * math.remainder(ratio * n, 1.0) + phase)
                             for ratio, amp, phase in terms)])
        for n in range(samples)
    ]
    return {"schema": "ssis-wave/1", "sample_rate_hz": rate, "sample_count": samples,
            "offset": offset, "components": parsed, "times_s": times, "values": values}
